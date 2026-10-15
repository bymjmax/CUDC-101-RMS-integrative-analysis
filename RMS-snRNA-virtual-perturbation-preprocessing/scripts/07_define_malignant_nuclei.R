#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "data.table", "ggplot2"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
})
ensure_output_dirs(CFG)

input_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_Step04B_inferCNV_score_added.rds")
assert_file(input_file, "Step04B Seurat object with inferCNV score")
object <- readRDS(input_file)
object$seurat_clusters <- as.character(object$seurat_clusters)

decisions <- fread(CFG$metadata$malignancy_decisions)
assert_columns(decisions, c("cluster", "malignancy_status", "malignancy_reason"), "Malignancy decision table")
decisions[, cluster := as.character(cluster)]
if (anyDuplicated(decisions$cluster)) stop("Malignancy decision table has duplicated clusters.")
if (!all(decisions$malignancy_status %in% c("Malignant", "Non-malignant", "Uncertain"))) {
  stop("Malignancy table contains an unsupported status.")
}

observed_clusters <- unique(object$seurat_clusters)
missing_decisions <- setdiff(observed_clusters, decisions$cluster)
if (length(missing_decisions)) {
  stop(
    "No audited malignancy decision exists for observed clusters: ",
    paste(missing_decisions, collapse = ", "),
    ". Review markers/inferCNV and update metadata/malignancy_cluster_decisions.tsv."
  )
}

reference_clusters <- as.character(fread(CFG$metadata$infercnv_references)$cluster)
if (any(decisions[cluster %in% reference_clusters, malignancy_status] != "Non-malignant")) {
  stop("Every inferCNV reference cluster must be classified as Non-malignant.")
}

cnv_summary_file <- file.path(CFG$paths$tables, "patient_snRNA_Step04B_inferCNV_score_by_cluster.tsv")
assert_file(cnv_summary_file, "Cluster-level inferCNV score table")
evidence <- merge(
  decisions[cluster %in% observed_clusters],
  fread(cnv_summary_file),
  by.x = "cluster",
  by.y = "seurat_clusters",
  all.x = TRUE
)

singleR_file <- file.path(CFG$paths$tables, "patient_snRNA_Step03A_SingleR_cluster_annotation_merged.tsv")
if (file.exists(singleR_file)) {
  singleR <- fread(singleR_file)
  singleR[, cluster := as.character(cluster)]
  evidence <- merge(evidence, singleR, by = "cluster", all.x = TRUE)
}
evidence[, cluster_order := suppressWarnings(as.numeric(cluster))]
setorder(evidence, cluster_order)
fwrite(evidence, file.path(CFG$paths$tables, "patient_snRNA_Step04D_cluster_malignancy_decision.tsv"), sep = "\t")

status_map <- setNames(decisions$malignancy_status, decisions$cluster)
reason_map <- setNames(decisions$malignancy_reason, decisions$cluster)
object$malignancy_status <- status_map[object$seurat_clusters]
object$malignancy_reason <- reason_map[object$seurat_clusters]
if (anyNA(object$malignancy_status)) stop("NA malignancy status was produced.")

metadata <- as.data.table(object@meta.data, keep.rownames = "cell")
status_counts <- metadata[, .(n_nuclei = .N), by = malignancy_status]
status_counts[, fraction := n_nuclei / sum(n_nuclei)]
fwrite(status_counts, file.path(CFG$paths$tables, "patient_snRNA_Step04D_malignancy_status_counts.tsv"), sep = "\t")

sample_counts <- metadata[, .(n_nuclei = .N), by = .(sample_id, original_id, malignancy_status)]
sample_counts[, sample_total := sum(n_nuclei), by = sample_id]
sample_counts[, fraction := n_nuclei / sample_total]
fwrite(sample_counts, file.path(CFG$paths$tables, "patient_snRNA_Step04D_malignancy_status_by_sample.tsv"), sep = "\t")

reduction <- choose_reduction(object, c("umap_integrated", "umap"))
if (!is.na(reduction)) {
  p_umap <- DimPlot(
    object,
    reduction = reduction,
    group.by = "malignancy_status",
    cols = c(Malignant = "#B2182B", `Non-malignant` = "#2166AC", Uncertain = "#999999"),
    pt.size = 0.25,
    shuffle = TRUE,
    raster = TRUE
  ) + ggtitle("Audited malignancy status") + theme_classic(base_size = 12)
  save_plot_pair(p_umap, file.path(CFG$paths$figures, "patient_snRNA_Step04D_UMAP_by_malignancy_status"), 6, 5)
}

p_cnv <- ggplot(metadata, aes(x = malignancy_status, y = inferCNV_score, fill = malignancy_status)) +
  geom_violin(scale = "width", linewidth = 0.2) +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  scale_fill_manual(values = c(Malignant = "#B2182B", `Non-malignant` = "#2166AC", Uncertain = "#999999")) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none") +
  labs(title = "CNV signal by malignancy status", x = NULL, y = "inferCNV score")
save_plot_pair(p_cnv, file.path(CFG$paths$figures, "patient_snRNA_Step04D_CNV_score_by_malignancy_status"), 5, 4)

full_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_Step04D_malignancy_status_added.rds")
atomic_save_rds(object, full_file)

malignant <- subset(object, subset = malignancy_status == "Malignant")
if (!ncol(malignant)) stop("No malignant nuclei were selected.")
malignant_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_Step04D_malignant_only.rds")
atomic_save_rds(malignant, malignant_file)
fwrite(
  as.data.table(malignant@meta.data, keep.rownames = "cell"),
  file.path(CFG$paths$tables, "patient_snRNA_Step04D_malignant_only_cell_metadata.tsv.gz"),
  sep = "\t"
)

write_session_info(file.path(CFG$paths$logs, "Step07_malignancy_sessionInfo.txt"))
cat("Step 07 complete. Status counts:\n")
print(status_counts)


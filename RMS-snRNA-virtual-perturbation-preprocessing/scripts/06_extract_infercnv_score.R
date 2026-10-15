#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "data.table", "ggplot2", "infercnv", "Matrix"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(infercnv)
  library(Matrix)
})
ensure_output_dirs(CFG)

infercnv_file <- select_existing_file(
  c(
    file.path(CFG$paths$infercnv, "patient_snRNA_inferCNV_object_FINAL_from_stage15_reference_10_11_14.rds"),
    file.path(CFG$paths$infercnv, "patient_snRNA_inferCNV_object_FINAL_reference_10_11_14.rds")
  ),
  "Final inferCNV object"
)
seurat_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_Step04_inferCNV_grouped.rds")
assert_file(seurat_file, "inferCNV-grouped Seurat object")

infercnv_object <- readRDS(infercnv_file)
object <- readRDS(seurat_file)
cnv_matrix <- infercnv_object@expr.data

cnv_cells <- colnames(cnv_matrix)
seurat_cells <- rownames(object@meta.data)
matched <- intersect(cnv_cells, seurat_cells)
if (length(matched) != length(cnv_cells)) {
  stop(
    "inferCNV cells must all match the Seurat metadata; matched ",
    length(matched), " of ", length(cnv_cells), "."
  )
}

center_setting <- CFG$infercnv$score_center
if (tolower(center_setting) == "auto") {
  gene_idx <- seq_len(min(1000L, nrow(cnv_matrix)))
  cell_idx <- seq_len(min(1000L, ncol(cnv_matrix)))
  sampled_values <- as.numeric(cnv_matrix[gene_idx, cell_idx, drop = FALSE])
  cnv_center <- if (stats::median(sampled_values, na.rm = TRUE) > 0.5) 1 else 0
} else {
  cnv_center <- suppressWarnings(as.numeric(center_setting))
  if (!is.finite(cnv_center)) stop("RMS_INFERCNV_SCORE_CENTER must be 'auto' or numeric.")
}

chunks <- split(
  seq_len(ncol(cnv_matrix)),
  ceiling(seq_len(ncol(cnv_matrix)) / CFG$infercnv$score_chunk_size)
)
scores <- numeric(ncol(cnv_matrix))
for (i in seq_along(chunks)) {
  idx <- chunks[[i]]
  message("CNV score chunk ", i, "/", length(chunks), " (", length(idx), " cells)")
  block <- cnv_matrix[, idx, drop = FALSE]
  scores[idx] <- Matrix::colMeans(abs(block - cnv_center), na.rm = TRUE)
  rm(block)
  gc(verbose = FALSE)
}

score_dt <- data.table(cell = cnv_cells, inferCNV_score = as.numeric(scores))
metadata <- as.data.table(object@meta.data, keep.rownames = "cell")
keep_columns <- intersect(
  c("cell", "sample_id", "original_id", "seurat_clusters", "inferCNV_group", "SingleR_HPCA_cluster_label", "SingleR_Blueprint_cluster_label"),
  names(metadata)
)
score_dt <- merge(score_dt, metadata[, ..keep_columns], by = "cell", all.x = TRUE)
fwrite(score_dt, file.path(CFG$paths$tables, "patient_snRNA_Step04B_inferCNV_score_by_cell.tsv.gz"), sep = "\t")

reference_clusters <- as.character(fread(CFG$metadata$infercnv_references)$cluster)
cluster_summary <- score_dt[, .(
  n_nuclei = .N,
  median_CNV_score = median(inferCNV_score, na.rm = TRUE),
  mean_CNV_score = mean(inferCNV_score, na.rm = TRUE),
  q25_CNV_score = quantile(inferCNV_score, 0.25, na.rm = TRUE),
  q75_CNV_score = quantile(inferCNV_score, 0.75, na.rm = TRUE)
), by = seurat_clusters]
cluster_summary[, reference_status := ifelse(seurat_clusters %in% reference_clusters, "Reference", "Observation")]

reference_scores <- score_dt[seurat_clusters %in% reference_clusters, inferCNV_score]
reference_median <- median(reference_scores, na.rm = TRUE)
reference_mad <- mad(reference_scores, na.rm = TRUE)
auxiliary_threshold <- reference_median + 3 * reference_mad
cluster_summary[, CNV_signal_class := fifelse(
  reference_status == "Reference",
  "Reference",
  fifelse(median_CNV_score > auxiliary_threshold, "CNV_high_candidate", "CNV_low_or_intermediate")
)]
cluster_summary[, cluster_order := suppressWarnings(as.numeric(seurat_clusters))]
setorder(cluster_summary, cluster_order)
fwrite(cluster_summary, file.path(CFG$paths$tables, "patient_snRNA_Step04B_inferCNV_score_by_cluster.tsv"), sep = "\t")

threshold_manifest <- data.table(
  infercnv_object = normalizePath(infercnv_file, winslash = "/", mustWork = TRUE),
  score_center = cnv_center,
  reference_median = reference_median,
  reference_mad = reference_mad,
  auxiliary_threshold_median_plus_3MAD = auxiliary_threshold,
  classification_role = "diagnostic_only_not_sole_malignancy_rule"
)
fwrite(threshold_manifest, file.path(CFG$paths$tables, "patient_snRNA_Step04B_CNV_score_parameters.tsv"), sep = "\t")

cluster_levels <- as.character(sort(as.numeric(unique(score_dt$seurat_clusters))))
score_dt[, reference_status := ifelse(seurat_clusters %in% reference_clusters, "Reference", "Observation")]
p <- ggplot(score_dt, aes(x = factor(seurat_clusters, levels = cluster_levels), y = inferCNV_score, fill = reference_status)) +
  geom_violin(scale = "width", linewidth = 0.15) +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.2, fill = "white") +
  geom_hline(yintercept = auxiliary_threshold, linetype = 2, linewidth = 0.35) +
  scale_fill_manual(values = c(Reference = "#4E79A7", Observation = "#BAB0AC")) +
  theme_classic(base_size = 12) +
  labs(title = "CNV signal across integrated clusters", x = "Cluster", y = "inferCNV score", fill = NULL)
save_plot_pair(p, file.path(CFG$paths$figures, "patient_snRNA_Step04B_inferCNV_score_by_cluster"), 8, 5)

score_map <- setNames(score_dt$inferCNV_score, score_dt$cell)
object$inferCNV_score <- score_map[rownames(object@meta.data)]
if (sum(!is.na(object$inferCNV_score)) != length(cnv_cells)) {
  warning("The number of scored cells in Seurat differs from the inferCNV matrix cell count.")
}
atomic_save_rds(object, file.path(CFG$paths$objects, "patient_snRNA_18samples_Step04B_inferCNV_score_added.rds"))
write_session_info(file.path(CFG$paths$logs, "Step06_inferCNV_score_sessionInfo.txt"))
cat("Step 06 complete: cell-level CNV signal added using center ", cnv_center, ".\n", sep = "")


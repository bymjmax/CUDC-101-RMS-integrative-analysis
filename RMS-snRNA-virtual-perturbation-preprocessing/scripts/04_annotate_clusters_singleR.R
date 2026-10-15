#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "data.table", "ggplot2", "SingleR", "celldex", "SummarizedExperiment"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(SingleR)
  library(celldex)
  library(SummarizedExperiment)
})

set.seed(CFG$seed)
ensure_output_dirs(CFG)
input_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_SCT_RPCA_integrated_clustered_FINAL_step02.rds")
assert_file(input_file, "Step02 integrated Seurat object")
object <- readRDS(input_file)
DefaultAssay(object) <- "SCT"
Idents(object) <- "seurat_clusters"

expr <- get_assay_layer(object, assay = "SCT", layer = "data")

run_cluster_singleR <- function(reference, prefix) {
  common <- intersect(rownames(expr), rownames(reference))
  if (length(common) < 1000L) {
    stop("Too few shared genes with ", prefix, " reference: ", length(common))
  }
  pred <- SingleR(
    test = expr[common, , drop = FALSE],
    ref = reference[common, ],
    labels = reference$label.main,
    clusters = object$seurat_clusters
  )
  dt <- as.data.table(as.data.frame(pred), keep.rownames = "cluster")
  setnames(dt, "labels", paste0(prefix, "_label"))
  pruned <- paste0(prefix, "_pruned_label")
  if ("pruned.labels" %in% names(dt)) setnames(dt, "pruned.labels", pruned)
  if (!pruned %in% names(dt)) dt[, (pruned) := get(paste0(prefix, "_label"))]
  dt[is.na(get(pruned)), (pruned) := get(paste0(prefix, "_label"))]
  dt[, cluster := as.character(cluster)]
  dt
}

hpca <- run_cluster_singleR(celldex::HumanPrimaryCellAtlasData(), "SingleR_HPCA")
blueprint <- run_cluster_singleR(celldex::BlueprintEncodeData(), "SingleR_Blueprint")

annotation <- merge(
  hpca[, .(cluster, SingleR_HPCA_label, SingleR_HPCA_pruned_label)],
  blueprint[, .(cluster, SingleR_Blueprint_label, SingleR_Blueprint_pruned_label)],
  by = "cluster",
  all = TRUE
)
sizes <- as.data.table(table(cluster = as.character(object$seurat_clusters)))
setnames(sizes, "N", "n_nuclei")
annotation <- merge(annotation, sizes, by = "cluster", all.x = TRUE)
annotation[, cluster_order := suppressWarnings(as.numeric(cluster))]
setorder(annotation, cluster_order)

fwrite(hpca, file.path(CFG$paths$tables, "patient_snRNA_Step03A_SingleR_HPCA_cluster_annotation.tsv"), sep = "\t")
fwrite(blueprint, file.path(CFG$paths$tables, "patient_snRNA_Step03A_SingleR_Blueprint_cluster_annotation.tsv"), sep = "\t")
fwrite(annotation, file.path(CFG$paths$tables, "patient_snRNA_Step03A_SingleR_cluster_annotation_merged.tsv"), sep = "\t")

hpca_map <- setNames(annotation$SingleR_HPCA_pruned_label, annotation$cluster)
blueprint_map <- setNames(annotation$SingleR_Blueprint_pruned_label, annotation$cluster)
object$SingleR_HPCA_cluster_label <- hpca_map[as.character(object$seurat_clusters)]
object$SingleR_Blueprint_cluster_label <- blueprint_map[as.character(object$seurat_clusters)]

p_hpca <- DimPlot(
  object, reduction = "umap_integrated", group.by = "SingleR_HPCA_cluster_label",
  label = TRUE, repel = TRUE, pt.size = 0.25, shuffle = TRUE, raster = TRUE
) + ggtitle("SingleR HPCA cluster-level annotation") + theme_classic(base_size = 12)
save_plot_pair(p_hpca, file.path(CFG$paths$figures, "patient_snRNA_Step03A_SingleR_HPCA_UMAP"), 9, 6)

p_blueprint <- DimPlot(
  object, reduction = "umap_integrated", group.by = "SingleR_Blueprint_cluster_label",
  label = TRUE, repel = TRUE, pt.size = 0.25, shuffle = TRUE, raster = TRUE
) + ggtitle("SingleR Blueprint/ENCODE cluster-level annotation") + theme_classic(base_size = 12)
save_plot_pair(p_blueprint, file.path(CFG$paths$figures, "patient_snRNA_Step03A_SingleR_Blueprint_UMAP"), 9, 6)

lineage_markers <- intersect(
  c("DES", "MYOG", "LYZ", "FCGR3A", "IL7R", "CD3G", "FN1", "COL1A2", "FLT1", "VWF"),
  rownames(object)
)
if (length(lineage_markers)) {
  p_lineage <- DotPlot(
    object, features = lineage_markers, group.by = "seurat_clusters", assay = "SCT", dot.scale = 5
  ) + RotatedAxis() + theme_classic(base_size = 11) +
    labs(title = "Lineage markers across integrated clusters", x = "Marker", y = "Cluster")
  save_plot_pair(p_lineage, file.path(CFG$paths$figures, "patient_snRNA_Step03B_lineage_marker_DotPlot_by_cluster"), 7, 5.5)
}

atomic_save_rds(object, file.path(CFG$paths$objects, "patient_snRNA_18samples_Step03A_SingleR_annotated.rds"))
write_session_info(file.path(CFG$paths$logs, "Step04_SingleR_sessionInfo.txt"))
cat("Step 04 complete: cluster-level SingleR labels added.\n")


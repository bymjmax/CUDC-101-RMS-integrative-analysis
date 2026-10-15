#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), "../.."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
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
assert_file(input_file, "Step04B object")
object <- readRDS(input_file)
DefaultAssay(object) <- "SCT"
object$original_integrated_cluster <- as.character(object$seurat_clusters)

markers <- list(
  `Vascular endothelium` = c("FLT1", "VWF"),
  Monocyte = c("LYZ", "FCGR3A"),
  `Mature muscle` = c("TNNT2", "NEB"),
  Fibroblast = c("FN1", "COL1A2"),
  Lymphocyte = c("IL7R", "CD3G"),
  `Malignant myocyte` = c("MEF2C", "MYOG", "MYH3"),
  `Early/myoblast RMS` = c("PAX3", "MEOX2", "PAX7", "MSC", "MYF5")
)
markers <- lapply(markers, intersect, y = rownames(object))
markers <- markers[lengths(markers) > 0L]

p <- DotPlot(
  object,
  features = markers,
  group.by = "original_integrated_cluster",
  assay = "SCT",
  dot.scale = 7
) + RotatedAxis() + theme_classic(base_size = 11) +
  labs(title = "Lineage-marker review of original integrated clusters", x = "Marker", y = "Cluster")
save_plot_pair(p, file.path(CFG$paths$figures, "optional_original_cluster_lineage_marker_review"), 10, 6)

cat("Optional lineage-marker review completed. This script does not modify classifications.\n")


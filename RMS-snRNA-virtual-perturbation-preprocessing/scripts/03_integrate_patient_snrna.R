#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "data.table", "ggplot2", "patchwork"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

set.seed(CFG$seed)
options(stringsAsFactors = FALSE, future.globals.maxSize = 120 * 1024^3)
ensure_output_dirs(CFG)

input_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_filtered_list.rds")
assert_file(input_file, "Patient snRNA filtered list")
objects <- readRDS(input_file)
if (length(objects) != CFG$balance$expected_samples) {
  stop("Expected ", CFG$balance$expected_samples, " snRNA objects; found ", length(objects), ".")
}

input_counts <- rbindlist(lapply(names(objects), function(sid) {
  data.table(sample_id = sid, cells = ncol(objects[[sid]]), genes = nrow(objects[[sid]]))
}))
fwrite(input_counts, file.path(CFG$paths$tables, "patient_snRNA_Step02_input_cell_count.tsv"), sep = "\t")

for (sid in names(objects)) {
  message("SCTransform: ", sid)
  DefaultAssay(objects[[sid]]) <- "RNA"
  objects[[sid]] <- SCTransform(
    objects[[sid]],
    variable.features.n = CFG$integration$nfeatures,
    vars.to.regress = NULL,
    return.only.var.genes = FALSE,
    verbose = FALSE
  )
  objects[[sid]]$sample_id <- sid
  objects[[sid]]$orig.ident <- sid
}
if (CFG$save_intermediates) {
  atomic_save_rds(objects, file.path(CFG$paths$objects, "patient_snRNA_18samples_SCT_list.rds"))
}

features <- SelectIntegrationFeatures(objects, nfeatures = CFG$integration$nfeatures)
writeLines(features, file.path(CFG$paths$tables, "patient_snRNA_SCT_integration_features.txt"))
objects <- PrepSCTIntegration(objects, anchor.features = features, verbose = TRUE)

for (sid in names(objects)) {
  message("RunPCA for RPCA integration: ", sid)
  objects[[sid]] <- RunPCA(objects[[sid]], features = features, npcs = CFG$integration$npcs, verbose = FALSE)
}

anchors <- FindIntegrationAnchors(
  object.list = objects,
  normalization.method = "SCT",
  anchor.features = features,
  reduction = "rpca",
  dims = CFG$integration$dims,
  verbose = TRUE
)
if (CFG$save_intermediates) {
  atomic_save_rds(anchors, file.path(CFG$paths$objects, "patient_snRNA_18samples_SCT_RPCA_anchors.rds"))
}

integrated <- IntegrateData(
  anchorset = anchors,
  normalization.method = "SCT",
  dims = CFG$integration$dims,
  verbose = TRUE
)
DefaultAssay(integrated) <- "integrated"
integrated <- RunPCA(integrated, npcs = CFG$integration$npcs, verbose = FALSE)
integrated <- RunUMAP(
  integrated,
  reduction = "pca",
  dims = CFG$integration$dims,
  reduction.name = "umap_integrated",
  reduction.key = "UMAPI_",
  seed.use = CFG$seed,
  verbose = FALSE
)
integrated <- FindNeighbors(integrated, reduction = "pca", dims = CFG$integration$dims, verbose = FALSE)
integrated <- FindClusters(
  integrated,
  resolution = CFG$integration$resolution,
  random.seed = CFG$seed,
  verbose = FALSE
)

sample_levels <- sort(unique(as.character(integrated$sample_id)))
sample_cols <- setNames(grDevices::hcl.colors(length(sample_levels), "Dynamic"), sample_levels)
cluster_levels <- sort(unique(as.character(integrated$seurat_clusters)))
cluster_cols <- setNames(grDevices::hcl.colors(length(cluster_levels), "Dark 3"), cluster_levels)

p_sample <- DimPlot(
  integrated, reduction = "umap_integrated", group.by = "sample_id",
  cols = sample_cols, pt.size = 0.35, shuffle = TRUE, raster = TRUE
) + ggtitle("Patient snRNA-seq: integrated UMAP by specimen") + theme_classic(base_size = 12)
save_plot_pair(p_sample, file.path(CFG$paths$figures, "patient_snRNA_Step02_integrated_UMAP_by_sample"), 8, 5.5)

p_cluster <- DimPlot(
  integrated, reduction = "umap_integrated", group.by = "seurat_clusters",
  cols = cluster_cols, label = TRUE, repel = TRUE, pt.size = 0.35,
  shuffle = TRUE, raster = TRUE
) + ggtitle("Patient snRNA-seq: integrated UMAP by cluster") + theme_classic(base_size = 12)
save_plot_pair(p_cluster, file.path(CFG$paths$figures, "patient_snRNA_Step02_integrated_UMAP_by_cluster"), 7, 5.5)

DefaultAssay(integrated) <- "SCT"
markers <- intersect(
  c("MEOX2", "PAX3", "PAX7", "MYF5", "MSC", "MYOD1", "MYOG", "MEF2C", "MYH3", "NCAM1", "CDH15", "EGFR", "ERBB2"),
  rownames(integrated)
)
if (length(markers)) {
  p_marker <- FeaturePlot(
    integrated,
    features = markers,
    reduction = "umap_integrated",
    pt.size = 0.5,
    ncol = 3,
    order = TRUE,
    min.cutoff = "q05",
    max.cutoff = "q98",
    keep.scale = "feature"
  ) & theme_classic(base_size = 10)
  save_plot_pair(p_marker, file.path(CFG$paths$figures, "patient_snRNA_Step02_myogenic_EGFR_ERBB2_FeaturePlot"), 12.5, 11.5)
}

composition <- as.data.table(table(
  cluster = integrated$seurat_clusters,
  sample_id = integrated$sample_id
))
setnames(composition, "N", "cell_count")
composition[, fraction_in_cluster := cell_count / sum(cell_count), by = cluster]
fwrite(composition, file.path(CFG$paths$tables, "patient_snRNA_Step02_cluster_composition_by_sample.tsv"), sep = "\t")

output_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_SCT_RPCA_integrated_clustered_FINAL_step02.rds")
atomic_save_rds(integrated, output_file)
write_session_info(file.path(CFG$paths$logs, "Step03_integration_sessionInfo.txt"))
cat("Step 03 complete: ", ncol(integrated), " nuclei in ", length(cluster_levels), " clusters.\n", sep = "")


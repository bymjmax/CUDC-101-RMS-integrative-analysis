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

input_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_Step04D_malignant_only.rds")
assert_file(input_file, "Step04D malignant-only object")
malignant <- readRDS(input_file)

sample_counts <- as.data.table(table(
  sample_id = malignant$sample_id,
  original_id = malignant$original_id
))
setnames(sample_counts, "N", "n_malignant_nuclei")
sample_counts <- sample_counts[n_malignant_nuclei > 0]
fwrite(sample_counts, file.path(CFG$paths$tables, "patient_snRNA_Step05_malignant_only_input_cell_count.tsv"), sep = "\t")
if (uniqueN(malignant$sample_id) != CFG$balance$expected_samples) {
  stop("Malignant-only object does not retain all ", CFG$balance$expected_samples, " snRNA specimens.")
}

DefaultAssay(malignant) <- "RNA"
objects <- SplitObject(malignant, split.by = "sample_id")
for (sid in names(objects)) {
  message("SCTransform malignant nuclei: ", sid)
  DefaultAssay(objects[[sid]]) <- "RNA"
  objects[[sid]] <- SCTransform(
    objects[[sid]],
    variable.features.n = CFG$integration$nfeatures,
    vars.to.regress = NULL,
    return.only.var.genes = FALSE,
    verbose = FALSE
  )
}
if (CFG$save_intermediates) {
  atomic_save_rds(objects, file.path(CFG$paths$objects, "patient_snRNA_malignant_only_SCT_list.rds"))
}

features <- SelectIntegrationFeatures(objects, nfeatures = CFG$integration$nfeatures)
writeLines(features, file.path(CFG$paths$tables, "patient_snRNA_Step05_malignant_SCT_integration_features.txt"))
objects <- PrepSCTIntegration(objects, anchor.features = features, verbose = TRUE)
for (sid in names(objects)) {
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
  atomic_save_rds(anchors, file.path(CFG$paths$objects, "patient_snRNA_malignant_only_SCT_RPCA_anchors.rds"))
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
  reduction.name = "umap_malignant",
  reduction.key = "UMAPM_",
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
p_sample <- DimPlot(
  integrated, reduction = "umap_malignant", group.by = "sample_id",
  cols = sample_cols, pt.size = 0.3, shuffle = TRUE, raster = TRUE
) + ggtitle("Malignant nuclei by specimen") + theme_classic(base_size = 12)
save_plot_pair(p_sample, file.path(CFG$paths$figures, "patient_snRNA_Step05_malignant_only_UMAP_by_sample"), 8, 5.5)

p_cluster <- DimPlot(
  integrated, reduction = "umap_malignant", group.by = "seurat_clusters",
  label = TRUE, repel = TRUE, pt.size = 0.3, shuffle = TRUE, raster = TRUE
) + ggtitle("Malignant nuclei by reintegrated cluster") + theme_classic(base_size = 12)
save_plot_pair(p_cluster, file.path(CFG$paths$figures, "patient_snRNA_Step05_malignant_only_UMAP_by_cluster"), 7, 5.5)

DefaultAssay(integrated) <- "SCT"
markers <- intersect(
  c("MEOX2", "PAX3", "PAX7", "MYF5", "MSC", "MYOD1", "MYOG", "MEF2C", "MYH3", "TNNT2", "NEB", "EGFR", "ERBB2"),
  rownames(integrated)
)
if (length(markers)) {
  p_dot <- DotPlot(integrated, features = markers, group.by = "seurat_clusters", assay = "SCT", dot.scale = 6) +
    RotatedAxis() + theme_classic(base_size = 11) +
    labs(title = "Developmental markers in malignant nuclei", x = "Marker", y = "Malignant cluster")
  save_plot_pair(p_dot, file.path(CFG$paths$figures, "patient_snRNA_Step05_malignant_only_developmental_marker_DotPlot"), 9, 5.5)
}

composition <- as.data.table(table(
  malignant_cluster = integrated$seurat_clusters,
  sample_id = integrated$sample_id
))
setnames(composition, "N", "n_nuclei")
composition[, fraction_in_cluster := n_nuclei / sum(n_nuclei), by = malignant_cluster]
fwrite(composition, file.path(CFG$paths$tables, "patient_snRNA_Step05_malignant_cluster_composition_by_sample.tsv"), sep = "\t")

output_file <- file.path(CFG$paths$objects, "patient_snRNA_malignant_only_Step05_integrated_clustered_FINAL.rds")
atomic_save_rds(integrated, output_file)
write_session_info(file.path(CFG$paths$logs, "Step08_malignant_reintegration_sessionInfo.txt"))
cat("Step 08 complete: malignant-only integrated object contains ", ncol(integrated), " nuclei.\n", sep = "")


#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "SeuratObject", "Matrix", "data.table"))
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})

set.seed(CFG$seed)
ensure_output_dirs(CFG)

input_dir <- CFG$paths$perturbation_inputs
matrix_dir <- file.path(input_dir, "grn_matrices")
dir.create(matrix_dir, recursive = TRUE, showWarnings = FALSE)

contexts <- c("All_malignant", CFG$development$allowed_states)
object_files <- setNames(
  file.path(input_dir, paste0(contexts, "_balanced_Seurat_object.rds")),
  contexts
)
invisible(lapply(names(object_files), function(context) {
  assert_file(object_files[[context]], paste0(context, " balanced Seurat object"))
}))

prepare_one <- function(context, object_file) {
  message("Preparing GRN input: ", context)
  object <- readRDS(object_file)
  object <- join_assay_layers_if_needed(object, assay = "RNA", layer_pattern = "^counts")
  DefaultAssay(object) <- "RNA"
  object <- NormalizeData(
    object,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = CFG$grn$scale_factor,
    verbose = FALSE
  )
  object <- FindVariableFeatures(
    object,
    assay = "RNA",
    selection.method = "vst",
    nfeatures = CFG$grn$n_hvg,
    verbose = FALSE
  )

  counts <- get_assay_layer(object, assay = "RNA", layer = "counts")
  normalized <- get_assay_layer(object, assay = "RNA", layer = "data")
  missing_targets <- setdiff(CFG$grn$target_genes, rownames(counts))
  if (length(missing_targets)) {
    stop(context, " is missing target genes: ", paste(missing_targets, collapse = ", "))
  }

  hvg <- VariableFeatures(object)
  candidates <- intersect(unique(c(hvg, CFG$grn$target_genes)), rownames(counts))
  detected <- Matrix::rowSums(counts[candidates, , drop = FALSE] > 0)
  genes <- names(detected)[detected >= CFG$grn$min_detected_cells]
  genes <- unique(c(genes, CFG$grn$target_genes))
  genes <- genes[genes %in% rownames(normalized)]

  matrix <- normalized[genes, Cells(object), drop = FALSE]
  if (CFG$grn$save_dense_matrix) {
    matrix <- as.matrix(matrix)
    storage.mode(matrix) <- "double"
  } else if (!inherits(matrix, "Matrix")) {
    matrix <- Matrix::Matrix(matrix, sparse = TRUE)
  }
  if (anyNA(matrix) || any(!is.finite(matrix))) stop(context, " GRN matrix contains invalid values.")

  matrix_file <- file.path(matrix_dir, paste0(context, "_GRN_input_matrix.rds"))
  atomic_save_rds(matrix, matrix_file)

  gene_manifest <- data.table(
    gene = candidates,
    detected_cells = as.integer(detected[candidates]),
    is_HVG = candidates %in% hvg,
    is_forced_target = candidates %in% CFG$grn$target_genes,
    retained = candidates %in% genes
  )
  gene_manifest[, retention_reason := fifelse(
    is_forced_target,
    "forced_target",
    fifelse(retained, paste0("detected_in_at_least_", CFG$grn$min_detected_cells, "_cells"), "low_detection")
  )]
  fwrite(gene_manifest, file.path(matrix_dir, paste0(context, "_GRN_gene_manifest.tsv")), sep = "\t")

  target_summary <- rbindlist(lapply(CFG$grn$target_genes, function(gene) {
    positive <- sum(counts[gene, Cells(object), drop = TRUE] > 0)
    data.table(
      context = context,
      gene = gene,
      positive_cells = positive,
      total_cells = ncol(object),
      positive_percentage = 100 * positive / ncol(object),
      total_raw_counts = as.numeric(sum(counts[gene, Cells(object), drop = TRUE])),
      included_as_HVG = gene %in% hvg,
      retained_in_GRN = gene %in% genes
    )
  }))
  fwrite(target_summary, file.path(matrix_dir, paste0(context, "_target_expression_summary.tsv")), sep = "\t")

  metadata <- as.data.table(object@meta.data, keep.rownames = "cell")
  metadata <- metadata[match(colnames(matrix), cell)]
  if (!identical(metadata$cell, colnames(matrix))) stop(context, " metadata order does not match matrix columns.")
  fwrite(metadata, file.path(matrix_dir, paste0(context, "_GRN_input_metadata.tsv.gz")), sep = "\t")

  data.table(
    context = context,
    object_file = normalizePath(object_file, winslash = "/", mustWork = TRUE),
    matrix_file = matrix_file,
    n_cells = ncol(matrix),
    n_genes = nrow(matrix),
    n_HVG_requested = CFG$grn$n_hvg,
    min_detected_cells = CFG$grn$min_detected_cells,
    targets_forced = paste(CFG$grn$target_genes, collapse = ";"),
    matrix_class = paste(class(matrix), collapse = ";")
  )
}

summary <- rbindlist(Map(prepare_one, names(object_files), unname(object_files)))
fwrite(summary, file.path(matrix_dir, "GRN_input_matrix_manifest.tsv"), sep = "\t")
write_session_info(file.path(CFG$paths$logs, "Step11_GRN_input_sessionInfo.txt"))
cat("Step 11 complete. These matrices are the boundary immediately before GRN construction.\n")
print(summary)


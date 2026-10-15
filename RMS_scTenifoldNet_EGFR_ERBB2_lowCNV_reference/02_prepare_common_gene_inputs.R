#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

required <- c("Seurat", "SeuratObject", "Matrix", "data.table")
missing <- required[
  !vapply(required, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing) > 0) {
  stop("Missing R packages: ", paste(missing, collapse = ", "))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
})

get_env_num <- function(name, default) {
  as.numeric(Sys.getenv(name, unset = as.character(default)))
}
get_env_int <- function(name, default) {
  as.integer(get_env_num(name, default))
}

read_fread_portable <- function(path) {
  if (!file.exists(path)) {
    stop("Input table not found:\n", path)
  }

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzip_bin <- Sys.which("gzip")

    if (!nzchar(gzip_bin)) {
      stop(
        "gzip executable was not found; ",
        "cannot read compressed table:\n",
        path
      )
    }

    return(
      fread(
        cmd = paste(
          shQuote(gzip_bin),
          "-dc",
          shQuote(path)
        ),
        showProgress = TRUE
      )
    )
  }

  fread(path, showProgress = TRUE)
}

PROJECT_ROOT <- Sys.getenv(
  "PROJECT_ROOT",
  unset = "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260714 scTenifoldKnk_control"
)
RESULT_DIR <- Sys.getenv("RESULT_DIR", unset = file.path(PROJECT_ROOT, "result"))

CONTROL_DEF_DIR <- file.path(RESULT_DIR, "01_control_definition")
OBJ_DIR <- file.path(CONTROL_DEF_DIR, "objects")
MANIFEST_FILE <- file.path(CONTROL_DEF_DIR, "tables", "matched_cell_manifest.tsv.gz")

OUT_DIR <- file.path(RESULT_DIR, "02_common_inputs")
MAT_DIR <- file.path(OUT_DIR, "matrices")
TAB_DIR <- file.path(OUT_DIR, "tables")
dir.create(MAT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

N_HVG <- get_env_int("N_HVG", 1500)
MIN_GENE_DETECTION_FRAC <- get_env_num("MIN_GENE_DETECTION_FRAC", 0.01)
MIN_GENE_DETECTION_CELLS <- get_env_int("MIN_GENE_DETECTION_CELLS", 20)
TARGETS <- c("EGFR", "ERBB2")

get_counts <- function(object, assay = "RNA") {
  assay_obj <- object[[assay]]

  if (inherits(assay_obj, "Assay5")) {
    layers <- SeuratObject::Layers(assay_obj)
    count_layers <- grep("^counts", layers, value = TRUE)
    if (length(count_layers) == 0) stop("No RNA counts layer found.")

    mats <- lapply(count_layers, function(layer_name) {
      SeuratObject::LayerData(
        object = object,
        assay = assay,
        layer = layer_name,
        fast = FALSE
      )
    })
    common_genes <- Reduce(intersect, lapply(mats, rownames))
    mats <- lapply(mats, function(x) x[common_genes, , drop = FALSE])
    mat <- do.call(cbind, mats)
    mat <- mat[, !duplicated(colnames(mat)), drop = FALSE]
    mat[, Cells(object), drop = FALSE]
  } else {
    GetAssayData(object, assay = assay, slot = "counts")
  }
}

log_normalize_sparse <- function(counts, scale_factor = 10000) {
  original_dimnames <- dimnames(counts)

  lib <- Matrix::colSums(counts)
  lib[lib <= 0] <- 1

  out <- counts %*% Matrix::Diagonal(x = scale_factor / lib)
  out@x <- log1p(out@x)
  dimnames(out) <- original_dimnames

  if (!identical(dimnames(out), original_dimnames)) {
    stop("Normalized sparse matrix dimnames were not preserved.")
  }

  out
}

control_obj <- readRDS(file.path(OBJ_DIR, "normal_muscle_control_matched.rds"))
malignant_obj <- readRDS(file.path(OBJ_DIR, "malignant_matched.rds"))
manifest <- read_fread_portable(MANIFEST_FILE)

control_counts <- get_counts(control_obj)
malignant_counts <- get_counts(malignant_obj)

common_genes <- intersect(rownames(control_counts), rownames(malignant_counts))
control_counts <- control_counts[common_genes, , drop = FALSE]
malignant_counts <- malignant_counts[common_genes, , drop = FALSE]

if (!all(TARGETS %in% common_genes)) {
  stop("EGFR/ERBB2 are not both present in the common RNA count matrices.")
}

min_control_detect <- max(
  MIN_GENE_DETECTION_CELLS,
  ceiling(MIN_GENE_DETECTION_FRAC * ncol(control_counts))
)
min_malignant_detect <- max(
  MIN_GENE_DETECTION_CELLS,
  ceiling(MIN_GENE_DETECTION_FRAC * ncol(malignant_counts))
)

det_control <- Matrix::rowSums(control_counts > 0)
det_malignant <- Matrix::rowSums(malignant_counts > 0)

eligible_genes <- common_genes[
  det_control >= min_control_detect &
    det_malignant >= min_malignant_detect
]

eligible_genes <- unique(c(eligible_genes, TARGETS))

if (length(eligible_genes) < 500) {
  stop(
    "Only ", length(eligible_genes),
    " genes passed detection in both contexts; at least 500 are required."
  )
}

control_norm_all <- log_normalize_sparse(control_counts[eligible_genes, , drop = FALSE])
malignant_norm_all <- log_normalize_sparse(malignant_counts[eligible_genes, , drop = FALSE])
combined_norm <- cbind(control_norm_all, malignant_norm_all)

row_mean <- Matrix::rowMeans(combined_norm)
row_mean_sq <- Matrix::rowMeans(combined_norm^2)
row_var <- pmax(row_mean_sq - row_mean^2, 0)

hvg_rank <- data.table(
  gene = rownames(combined_norm),
  variance = as.numeric(row_var),
  mean_log_expression = as.numeric(row_mean),
  control_detected_cells = det_control[rownames(combined_norm)],
  malignant_detected_cells = det_malignant[rownames(combined_norm)]
)
setorder(hvg_rank, -variance, -mean_log_expression, gene)

genes_use <- unique(c(head(hvg_rank$gene, N_HVG), TARGETS))
genes_use <- genes_use[genes_use %in% rownames(combined_norm)]

control_counts_use <- control_counts[genes_use, , drop = FALSE]
malignant_counts_use <- malignant_counts[genes_use, , drop = FALSE]
control_norm_use <- control_norm_all[genes_use, , drop = FALSE]
malignant_norm_use <- malignant_norm_all[genes_use, , drop = FALSE]

stopifnot(
  identical(rownames(control_norm_use), rownames(malignant_norm_use)),
  identical(rownames(control_counts_use), rownames(malignant_counts_use))
)

saveRDS(control_counts_use, file.path(MAT_DIR, "normal_muscle_control_counts_common.rds"))
saveRDS(malignant_counts_use, file.path(MAT_DIR, "malignant_matched_counts_common.rds"))
saveRDS(control_norm_use, file.path(MAT_DIR, "normal_muscle_control_log_normalized_common.rds"))
saveRDS(malignant_norm_use, file.path(MAT_DIR, "malignant_matched_log_normalized_common.rds"))

writeLines(genes_use, file.path(TAB_DIR, "common_network_gene_universe.txt"))
fwrite(hvg_rank, file.path(TAB_DIR, "common_gene_variance_ranking.tsv"), sep = "\t")
fwrite(
  data.table(
    parameter = c(
      "N_HVG",
      "MIN_GENE_DETECTION_FRAC",
      "MIN_GENE_DETECTION_CELLS",
      "n_common_genes_before_filter",
      "n_eligible_genes_both_contexts",
      "n_network_genes",
      "n_control_cells",
      "n_malignant_cells"
    ),
    value = c(
      N_HVG,
      MIN_GENE_DETECTION_FRAC,
      MIN_GENE_DETECTION_CELLS,
      length(common_genes),
      length(eligible_genes),
      length(genes_use),
      ncol(control_counts_use),
      ncol(malignant_counts_use)
    )
  ),
  file.path(TAB_DIR, "common_input_parameters.tsv"),
  sep = "\t"
)

target_qc <- rbindlist(list(
  data.table(
    context = "normal_muscle_control",
    gene = TARGETS,
    positive_cells = Matrix::rowSums(control_counts_use[TARGETS, ] > 0),
    total_cells = ncol(control_counts_use),
    positive_fraction = Matrix::rowMeans(control_counts_use[TARGETS, ] > 0),
    mean_log_expression = Matrix::rowMeans(control_norm_use[TARGETS, ])
  ),
  data.table(
    context = "malignant_matched",
    gene = TARGETS,
    positive_cells = Matrix::rowSums(malignant_counts_use[TARGETS, ] > 0),
    total_cells = ncol(malignant_counts_use),
    positive_fraction = Matrix::rowMeans(malignant_counts_use[TARGETS, ] > 0),
    mean_log_expression = Matrix::rowMeans(malignant_norm_use[TARGETS, ])
  )
))
fwrite(target_qc, file.path(TAB_DIR, "common_input_target_QC.tsv"), sep = "\t")

# Preserve matched metadata for downstream sample-level checks.
fwrite(
  manifest,
  file.path(TAB_DIR, "matched_cell_manifest_copy.tsv.gz"),
  sep = "\t"
)

capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

cat("Common input preparation completed.\n")
cat("Network genes:", length(genes_use), "\n")
cat("Control cells:", ncol(control_counts_use), "\n")
cat("Malignant cells:", ncol(malignant_counts_use), "\n")
cat("Output:", OUT_DIR, "\n")

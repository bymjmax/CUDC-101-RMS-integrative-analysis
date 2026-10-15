#!/usr/bin/env Rscript

# =============================================================================
# 01B_recompute_marker_QC_from_matched_objects.R
#
# Recomputes marker-program QC from the two matched RNA-only Seurat objects.
# This does NOT change cell selection and does NOT re-read the 8.1-GB full
# Step04B object.
#
# The previous NA scores arose because sparse matrix multiplication could drop
# column names. This script explicitly restores dimnames after normalization.
# =============================================================================

options(stringsAsFactors = FALSE)
options(bitmapType = "cairo")

required <- c("Seurat", "SeuratObject", "Matrix", "data.table", "ggplot2")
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
  library(ggplot2)
})

PROJECT_ROOT <- Sys.getenv(
  "PROJECT_ROOT",
  unset = "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260714 scTenifoldKnk_control"
)
RESULT_DIR <- Sys.getenv("RESULT_DIR", unset = file.path(PROJECT_ROOT, "result"))

BASE_DIR <- file.path(RESULT_DIR, "01_control_definition")
OBJECT_DIR <- file.path(BASE_DIR, "objects")
TABLE_DIR <- file.path(BASE_DIR, "tables")
FIGURE_DIR <- file.path(BASE_DIR, "figures")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

control_file <- file.path(OBJECT_DIR, "normal_muscle_control_matched.rds")
malignant_file <- file.path(OBJECT_DIR, "malignant_matched.rds")
manifest_file <- file.path(TABLE_DIR, "matched_cell_manifest.tsv.gz")

stopifnot(
  file.exists(control_file),
  file.exists(malignant_file),
  file.exists(manifest_file)
)

get_counts <- function(object, assay = "RNA") {
  assay_obj <- object[[assay]]

  if (inherits(assay_obj, "Assay5")) {
    layers <- SeuratObject::Layers(assay_obj)
    count_layers <- grep("^counts", layers, value = TRUE)
    if (length(count_layers) == 0) {
      stop("No RNA counts layer found.")
    }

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
    mat <- mat[, Cells(object), drop = FALSE]
    return(mat)
  }

  GetAssayData(object, assay = assay, slot = "counts")
}

log_normalize_sparse <- function(counts, scale_factor = 10000) {
  original_dimnames <- dimnames(counts)

  library_size <- Matrix::colSums(counts)
  library_size[library_size <= 0] <- 1

  normalized <- counts %*%
    Matrix::Diagonal(x = scale_factor / library_size)

  normalized@x <- log1p(normalized@x)
  dimnames(normalized) <- original_dimnames

  if (!identical(dimnames(normalized), original_dimnames)) {
    stop("Failed to preserve normalized-matrix dimnames.")
  }

  normalized
}

marker_sets <- list(
  Normal_mature_muscle = c(
    "TNNT2", "TNNT3", "TNNI1", "TNNI2", "NEB",
    "ACTN2", "CKM", "MYH2", "MYH7", "DES"
  ),
  Malignant_myogenic = c(
    "PAX3", "PAX7", "MYF5", "MYOD1", "MYOG",
    "MEOX2", "MYH3", "MYH8"
  ),
  Immune = c(
    "PTPRC", "LST1", "TYROBP", "FCER1G",
    "CD3D", "NKG7", "CD79A"
  ),
  Endothelial = c(
    "PECAM1", "VWF", "KDR", "EMCN", "ENG"
  ),
  Fibroblast_stromal = c(
    "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL6A1"
  )
)

contexts <- list(
  normal_muscle_control = readRDS(control_file),
  malignant_matched = readRDS(malignant_file)
)

# Read the gzipped manifest without requiring the optional R.utils package.
if (grepl("\\.gz$", manifest_file, ignore.case = TRUE)) {
  gzip_bin <- Sys.which("gzip")
  if (!nzchar(gzip_bin)) {
    stop("gzip executable was not found; cannot read matched-cell manifest.")
  }
  manifest <- fread(
    cmd = paste(shQuote(gzip_bin), "-dc", shQuote(manifest_file)),
    showProgress = TRUE
  )
} else {
  manifest <- fread(manifest_file, showProgress = TRUE)
}
manifest[, cell := as.character(cell)]

score_rows <- list()
gene_rows <- list()

for (context_name in names(contexts)) {
  object <- contexts[[context_name]]
  counts <- get_counts(object)

  if (!identical(colnames(counts), Cells(object))) {
    counts <- counts[, Cells(object), drop = FALSE]
  }

  marker_genes <- unique(intersect(unlist(marker_sets), rownames(counts)))
  if (length(marker_genes) == 0) {
    stop("No marker genes were found for context: ", context_name)
  }

  marker_counts <- counts[marker_genes, , drop = FALSE]
  marker_norm <- log_normalize_sparse(marker_counts)

  stopifnot(
    identical(colnames(marker_norm), colnames(marker_counts)),
    identical(rownames(marker_norm), rownames(marker_counts))
  )

  context_scores <- data.table(
    cell = colnames(marker_norm),
    context = context_name
  )

  for (program_name in names(marker_sets)) {
    genes_use <- intersect(marker_sets[[program_name]], rownames(marker_norm))

    score_name <- paste0("score_", program_name)

    if (length(genes_use) == 0) {
      context_scores[, (score_name) := NA_real_]
    } else {
      values <- Matrix::colMeans(
        marker_norm[genes_use, , drop = FALSE]
      )
      names(values) <- colnames(marker_norm)
      context_scores[, (score_name) := values[cell]]
    }
  }

  score_rows[[context_name]] <- context_scores

  gene_rows[[context_name]] <- data.table(
    context = context_name,
    gene = rownames(marker_norm),
    positive_cells = Matrix::rowSums(marker_counts > 0),
    total_cells = ncol(marker_counts),
    positive_fraction = Matrix::rowMeans(marker_counts > 0),
    mean_log_normalized_expression = Matrix::rowMeans(marker_norm)
  )
}

scores <- rbindlist(score_rows, fill = TRUE)
gene_qc <- rbindlist(gene_rows, fill = TRUE)

if (anyDuplicated(scores$cell) > 0) {
  stop("Duplicated cells found in corrected marker-score table.")
}

score_columns <- grep("^score_", names(scores), value = TRUE)

if (all(vapply(scores[, ..score_columns], function(x) all(is.na(x)), logical(1)))) {
  stop("All corrected marker scores are still NA.")
}

manifest_corrected <- copy(manifest)
for (nm in score_columns) {
  manifest_corrected[, (nm) := scores[[nm]][match(cell, scores$cell)]]
}

context_summary <- manifest_corrected[, c(
  list(
    n_nuclei = .N,
    n_samples = uniqueN(analysis_sample),
    largest_sample_fraction = max(table(analysis_sample)) / .N,
    median_inferCNV_score = median(inferCNV_score, na.rm = TRUE)
  ),
  lapply(.SD, mean, na.rm = TRUE)
), by = context, .SDcols = score_columns]

fwrite(
  scores,
  file.path(TABLE_DIR, "marker_program_scores_corrected.tsv.gz"),
  sep = "\t"
)
fwrite(
  manifest_corrected,
  file.path(TABLE_DIR, "matched_cell_manifest_marker_QC_corrected.tsv.gz"),
  sep = "\t"
)
fwrite(
  context_summary,
  file.path(TABLE_DIR, "context_marker_CNV_summary_corrected.tsv"),
  sep = "\t"
)
fwrite(
  gene_qc,
  file.path(TABLE_DIR, "marker_gene_expression_QC.tsv"),
  sep = "\t"
)

cat("Corrected context marker/CNV summary:\n")
print(context_summary)

# Long-form program scores.
long_dt <- melt(
  scores,
  id.vars = c("cell", "context"),
  measure.vars = score_columns,
  variable.name = "marker_program",
  value.name = "score"
)

long_dt[, marker_program := factor(
  marker_program,
  levels = paste0("score_", names(marker_sets)),
  labels = gsub("_", " ", names(marker_sets))
)]

p_program <- ggplot(
  long_dt[is.finite(score)],
  aes(x = marker_program, y = score, fill = context)
) +
  geom_boxplot(
    outlier.size = 0.15,
    linewidth = 0.28,
    position = position_dodge(width = 0.76)
  ) +
  theme_classic(base_size = 11) +
  labs(
    title = "Marker-program QC of matched contexts",
    x = NULL,
    y = "Mean log-normalized marker expression",
    fill = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 35, hjust = 1, colour = "black"),
    axis.text.y = element_text(colour = "black"),
    legend.position = "top"
  )

ggsave(
  file.path(FIGURE_DIR, "context_marker_program_QC_corrected.png"),
  p_program,
  width = 9,
  height = 5.2,
  dpi = 450
)
ggsave(
  file.path(FIGURE_DIR, "context_marker_program_QC_corrected.pdf"),
  p_program,
  width = 9,
  height = 5.2
)

# Per-gene bubble plot.
gene_qc[, context := factor(
  context,
  levels = c("normal_muscle_control", "malignant_matched")
)]

p_gene <- ggplot(
  gene_qc,
  aes(
    x = context,
    y = gene,
    size = positive_fraction * 100,
    colour = mean_log_normalized_expression
  )
) +
  geom_point(alpha = 0.9) +
  scale_size_area(max_size = 9, name = "Positive nuclei (%)") +
  scale_colour_gradient(
    low = "grey90",
    high = "black",
    name = "Mean log expression"
  ) +
  theme_classic(base_size = 10.5) +
  labs(
    title = "Marker-gene expression QC",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 25, hjust = 1, colour = "black"),
    axis.text.y = element_text(face = "italic", colour = "black")
  )

ggsave(
  file.path(FIGURE_DIR, "marker_gene_expression_QC_bubbleplot.png"),
  p_gene,
  width = 7.2,
  height = 8.3,
  dpi = 450
)
ggsave(
  file.path(FIGURE_DIR, "marker_gene_expression_QC_bubbleplot.pdf"),
  p_gene,
  width = 7.2,
  height = 8.3
)

capture.output(
  sessionInfo(),
  file = file.path(BASE_DIR, "sessionInfo_01B_marker_QC.txt")
)

cat("\nMarker QC recomputation completed.\n")
cat("Scores table:\n")
cat(file.path(TABLE_DIR, "marker_program_scores_corrected.tsv.gz"), "\n")
cat("Summary:\n")
cat(file.path(TABLE_DIR, "context_marker_CNV_summary_corrected.tsv"), "\n")

#!/usr/bin/env Rscript

# =============================================================================
# Direct Step04R2 control definition for RMS scTenifoldKnk control analysis
#
# Groups are defined ONLY by Step04R2_final_class:
#   normal_muscle_like_low_CNV -> internal normal-muscle-like control
#   malignant_candidate        -> malignant pool
#   TME_non_malignant          -> excluded from the main control analysis
#   ambiguous_low_CNV          -> excluded
#
# No second inferCNV threshold is applied. inferCNV is used only for QC.
# All Step04R2-defined control nuclei are retained. Malignant nuclei are
# sampled within the same sample/patient to match the control count exactly.
# =============================================================================

options(stringsAsFactors = FALSE)
options(bitmapType = "cairo")

required_packages <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table", "ggplot2"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

get_env_num <- function(name, default) {
  as.numeric(Sys.getenv(name, unset = as.character(default)))
}

get_env_int <- function(name, default) {
  as.integer(get_env_num(name, default))
}

find_column <- function(
    column_names,
    exact_names = character(),
    regex_patterns = character(),
    required = TRUE,
    label = "column") {
  for (candidate in exact_names) {
    hit <- column_names[tolower(column_names) == tolower(candidate)]
    if (length(hit) > 0) return(hit[1])
  }

  for (pattern in regex_patterns) {
    hit <- grep(
      pattern,
      column_names,
      ignore.case = TRUE,
      perl = TRUE,
      value = TRUE
    )
    if (length(hit) > 0) return(hit[1])
  }

  if (required) {
    stop(
      "Cannot identify ", label, ".\nAvailable columns:\n",
      paste(column_names, collapse = "\n")
    )
  }

  NA_character_
}

read_table_portable <- function(path) {
  if (!file.exists(path)) stop("Input table not found:\n", path)

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzip_bin <- Sys.which("gzip")
    if (!nzchar(gzip_bin)) {
      stop("gzip executable was not found; cannot read compressed table.")
    }

    return(
      fread(
        cmd = paste(shQuote(gzip_bin), "-dc", shQuote(path)),
        showProgress = TRUE
      )
    )
  }

  fread(path, showProgress = TRUE)
}

# Extract and join RNA count layers from a Seurat v5 object.
get_rna_counts <- function(object, assay_name = "RNA") {
  if (!assay_name %in% names(object@assays)) {
    stop("Assay not found: ", assay_name)
  }

  assay_object <- object[[assay_name]]

  if (inherits(assay_object, "Assay5")) {
    layer_names <- SeuratObject::Layers(assay_object)
    count_layers <- grep("^counts", layer_names, value = TRUE)

    if (length(count_layers) == 0) {
      stop("No RNA counts layer was found in the Assay5 object.")
    }

    count_matrices <- lapply(count_layers, function(layer_name) {
      SeuratObject::LayerData(
        object = object,
        assay = assay_name,
        layer = layer_name,
        fast = FALSE
      )
    })

    common_genes <- Reduce(intersect, lapply(count_matrices, rownames))
    if (length(common_genes) == 0) {
      stop("RNA count layers do not share a common gene set.")
    }

    count_matrices <- lapply(count_matrices, function(x) {
      x[common_genes, , drop = FALSE]
    })

    counts <- do.call(cbind, count_matrices)
    counts <- counts[, !duplicated(colnames(counts)), drop = FALSE]

    missing_cells <- setdiff(Cells(object), colnames(counts))
    if (length(missing_cells) > 0) {
      stop(
        "RNA count layers are missing ", length(missing_cells),
        " cells from the Seurat object."
      )
    }

    return(counts[, Cells(object), drop = FALSE])
  }

  # Seurat v4-compatible fallback.
  GetAssayData(object, assay = assay_name, slot = "counts")
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  median(x)
}

# -----------------------------------------------------------------------------
# Paths and parameters
# -----------------------------------------------------------------------------

PROJECT_ROOT <- Sys.getenv(
  "PROJECT_ROOT",
  unset = paste0(
    "/mnt/sda/Public/Project/0_TeamMember/yuhui/",
    "20260714 scTenifoldKnk_control"
  )
)

DATA_DIR <- Sys.getenv("DATA_DIR", unset = file.path(PROJECT_ROOT, "data"))
RESULT_DIR <- Sys.getenv("RESULT_DIR", unset = file.path(PROJECT_ROOT, "result"))

INPUT_DIR <- file.path(DATA_DIR, "input")
OUT_DIR <- file.path(RESULT_DIR, "01_control_definition")
TAB_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR <- file.path(OUT_DIR, "figures")
OBJ_DIR <- file.path(OUT_DIR, "objects")

for (directory in c(OUT_DIR, TAB_DIR, FIG_DIR, OBJ_DIR)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

OBJECT_FILE <- file.path(
  INPUT_DIR,
  "patient_snRNA_18samples_Step04B_inferCNV_score_added.rds"
)

CLASS_FILE <- file.path(
  INPUT_DIR,
  "Step04R2_cell_level_consensus_classification.tsv.gz"
)

if (!file.exists(OBJECT_FILE)) stop("Step04B object not found:\n", OBJECT_FILE)
if (!file.exists(CLASS_FILE)) stop("Step04R2 table not found:\n", CLASS_FILE)

CONTROL_CLASS <- "normal_muscle_like_low_CNV"
MALIGNANT_CLASS <- "malignant_candidate"
TME_CLASS <- "TME_non_malignant"
AMBIGUOUS_CLASS <- "ambiguous_low_CNV"

# Reviewed expected counts. Differences trigger a warning, not silent reuse.
EXPECTED_COUNTS <- c(
  malignant_candidate = 111505L,
  normal_muscle_like_low_CNV = 712L,
  TME_non_malignant = 10221L,
  ambiguous_low_CNV = 353L
)

MIN_CONTROL_CELLS <- get_env_int("MIN_CONTROL_CELLS", 500)
MIN_SHARED_SAMPLES <- get_env_int("MIN_SHARED_SAMPLES", 3)
MIN_CELLS_PER_SAMPLE_WARNING <- get_env_int("MIN_CELLS_PER_SAMPLE", 30)
MIN_TARGET_POS_CELLS <- get_env_int("MIN_TARGET_POS_CELLS", 20)
MIN_TARGET_POS_FRAC <- get_env_num("MIN_TARGET_POS_FRAC", 0.01)
ALLOW_LOW_TARGET <- get_env_int("ALLOW_LOW_TARGET", 0)
RANDOM_SEED <- get_env_int("RANDOM_SEED", 1234)

TARGET_GENES <- c("EGFR", "ERBB2")

cat("============================================================\n")
cat("Direct Step04R2 final-class control definition\n")
cat("Start:", as.character(Sys.time()), "\n")
cat("============================================================\n")

# -----------------------------------------------------------------------------
# Load object and final classification
# -----------------------------------------------------------------------------

cat("\nReading complete Step04B object:\n", OBJECT_FILE, "\n")
patient_object <- readRDS(OBJECT_FILE)
cat(
  "Object dimensions:", nrow(patient_object), "features x",
  ncol(patient_object), "nuclei\n"
)

cat("\nReading Step04R2 consensus table:\n", CLASS_FILE, "\n")
consensus_dt <- read_table_portable(CLASS_FILE)
cat(
  "Consensus table:", nrow(consensus_dt), "rows x",
  ncol(consensus_dt), "columns\n"
)

cell_column <- find_column(
  names(consensus_dt),
  exact_names = c("cell", "cell_id", "barcode", "cell_barcode", "nucleus"),
  regex_patterns = c("^cell$", "^cell[_-]?id$", "^barcode$"),
  label = "cell identifier column"
)

final_class_column <- find_column(
  names(consensus_dt),
  exact_names = "Step04R2_final_class",
  regex_patterns = "^Step04R2[_-]?final[_-]?class$",
  label = "Step04R2_final_class column"
)

consensus_dt[, (cell_column) := as.character(get(cell_column))]
consensus_dt[, (final_class_column) := as.character(get(final_class_column))]

if (anyDuplicated(consensus_dt[[cell_column]]) > 0) {
  stop("Duplicated cell identifiers exist in the Step04R2 table.")
}

class_count <- consensus_dt[, .N, by = final_class_column]
setnames(class_count, final_class_column, "Step04R2_final_class")
setorder(class_count, -N)

fwrite(
  class_count,
  file.path(TAB_DIR, "Step04R2_final_class_counts.tsv"),
  sep = "\t"
)

cat("\nStep04R2 final-class counts:\n")
print(class_count)

required_classes <- names(EXPECTED_COUNTS)
missing_classes <- setdiff(required_classes, class_count$Step04R2_final_class)
if (length(missing_classes) > 0) {
  stop("Expected Step04R2 classes are absent: ", paste(missing_classes, collapse = ", "))
}

observed_counts <- setNames(class_count$N, class_count$Step04R2_final_class)
for (class_name in names(EXPECTED_COUNTS)) {
  if (observed_counts[[class_name]] != EXPECTED_COUNTS[[class_name]]) {
    warning(
      "Observed count for ", class_name, " is ", observed_counts[[class_name]],
      "; reviewed expected count is ", EXPECTED_COUNTS[[class_name]], "."
    )
  }
}

# -----------------------------------------------------------------------------
# Match every Step04B nucleus to Step04R2
# -----------------------------------------------------------------------------

object_cells <- Cells(patient_object)
match_index <- match(object_cells, consensus_dt[[cell_column]])
n_matched <- sum(!is.na(match_index))

cat(
  "\nMatched nuclei to Step04R2:", n_matched, "/", length(object_cells),
  paste0(" (", round(100 * n_matched / length(object_cells), 3), "%)"), "\n"
)

if (n_matched != length(object_cells)) {
  stop("Not all Step04B cells matched Step04R2; analysis stopped.")
}

metadata_dt <- as.data.table(patient_object@meta.data, keep.rownames = "cell")
metadata_dt[, cell := as.character(cell)]

if (!identical(metadata_dt$cell, object_cells)) {
  stop("Seurat metadata order does not match Cells(patient_object).")
}

metadata_dt[, Step04R2_final_class := consensus_dt[[final_class_column]][match_index]]

# Preserve all Step04R2 columns with a prefix for traceability.
for (column_name in setdiff(names(consensus_dt), cell_column)) {
  metadata_dt[, (paste0("consensus__", column_name)) := consensus_dt[[column_name]][match_index]]
}

sample_column <- find_column(
  names(metadata_dt),
  exact_names = c("sample_id", "original_id", "orig.ident"),
  regex_patterns = c("^sample[_-]?id$", "^original[_-]?id$", "^orig\\.ident$"),
  label = "sample column"
)

cluster_column <- find_column(
  names(metadata_dt),
  exact_names = c("original_integrated_cluster", "seurat_clusters", "cluster"),
  regex_patterns = c("original.*cluster", "^seurat_clusters$", "^cluster$"),
  required = FALSE,
  label = "cluster column"
)

infercnv_column <- find_column(
  names(metadata_dt),
  exact_names = c("inferCNV_score", "infercnv_score"),
  regex_patterns = c("^infercnv.*score$", "cnv.*score"),
  required = FALSE,
  label = "inferCNV score column"
)

metadata_dt[, analysis_sample := as.character(get(sample_column))]
metadata_dt[, analysis_cluster := if (!is.na(cluster_column)) as.character(get(cluster_column)) else NA_character_]

if (anyNA(metadata_dt$analysis_sample) || any(metadata_dt$analysis_sample == "")) {
  stop("Missing sample identifiers were found.")
}

if (!is.na(infercnv_column)) {
  metadata_dt[, inferCNV_score_for_QC := suppressWarnings(as.numeric(get(infercnv_column)))]
} else {
  metadata_dt[, inferCNV_score_for_QC := NA_real_]
  warning("No inferCNV score column found; final Step04R2 class is still used directly.")
}

# -----------------------------------------------------------------------------
# Direct group selection: no repeated CNV filter
# -----------------------------------------------------------------------------

control_cells_all <- metadata_dt[
  Step04R2_final_class == CONTROL_CLASS,
  cell
]

malignant_cells_all <- metadata_dt[
  Step04R2_final_class == MALIGNANT_CLASS,
  cell
]

cat("\nDirect Step04R2 group definition:\n")
cat("Control class:", CONTROL_CLASS, "| nuclei:", length(control_cells_all), "\n")
cat("Malignant class:", MALIGNANT_CLASS, "| nuclei:", length(malignant_cells_all), "\n")
cat("Excluded TME class:", TME_CLASS, "| nuclei:", observed_counts[[TME_CLASS]], "\n")
cat("Excluded ambiguous class:", AMBIGUOUS_CLASS, "| nuclei:", observed_counts[[AMBIGUOUS_CLASS]], "\n")
cat("Secondary inferCNV filtering: FALSE\n")

if (length(control_cells_all) < MIN_CONTROL_CELLS) {
  stop(
    "Only ", length(control_cells_all), " Step04R2-defined control nuclei are available; ",
    "minimum required is ", MIN_CONTROL_CELLS, "."
  )
}

# -----------------------------------------------------------------------------
# Exact within-sample matching
# -----------------------------------------------------------------------------

control_by_sample <- metadata_dt[
  Step04R2_final_class == CONTROL_CLASS,
  .(n_control = .N),
  by = analysis_sample
]

malignant_by_sample <- metadata_dt[
  Step04R2_final_class == MALIGNANT_CLASS,
  .(n_malignant_available = .N),
  by = analysis_sample
]

sample_pairing <- merge(
  control_by_sample,
  malignant_by_sample,
  by = "analysis_sample",
  all.x = TRUE
)

sample_pairing[is.na(n_malignant_available), n_malignant_available := 0L]
sample_pairing[, enough_malignant := n_malignant_available >= n_control]
sample_pairing[, low_control_count_warning := n_control < MIN_CELLS_PER_SAMPLE_WARNING]
sample_pairing[, selected_n_per_context := n_control]
setorder(sample_pairing, -n_control, analysis_sample)

fwrite(sample_pairing, file.path(TAB_DIR, "sample_pairing_QC.tsv"), sep = "\t")

cat("\nControl distribution and malignant availability by sample:\n")
print(sample_pairing)

if (nrow(sample_pairing) < MIN_SHARED_SAMPLES) {
  stop(
    "Control nuclei occur in only ", nrow(sample_pairing),
    " samples; minimum required is ", MIN_SHARED_SAMPLES, "."
  )
}

if (any(!sample_pairing$enough_malignant)) {
  failed <- sample_pairing[enough_malignant == FALSE]
  stop(
    "Insufficient malignant nuclei for exact within-sample matching:\n",
    paste(
      paste0(
        failed$analysis_sample,
        ": control=", failed$n_control,
        ", malignant=", failed$n_malignant_available
      ),
      collapse = "\n"
    )
  )
}

selected_control <- control_cells_all

selected_malignant <- unlist(
  lapply(seq_len(nrow(sample_pairing)), function(i) {
    sid <- sample_pairing$analysis_sample[i]
    n_take <- sample_pairing$n_control[i]
    pool <- metadata_dt[
      analysis_sample == sid & Step04R2_final_class == MALIGNANT_CLASS,
      cell
    ]

    set.seed(RANDOM_SEED + i)
    sample(pool, n_take, replace = FALSE)
  }),
  use.names = FALSE
)

if (length(selected_control) != length(selected_malignant)) {
  stop("Matched control and malignant counts are unequal.")
}

if (length(selected_control) != length(control_cells_all)) {
  stop("Not all Step04R2-defined control nuclei were retained.")
}

max_control_sample_fraction <- max(sample_pairing$n_control) / sum(sample_pairing$n_control)
if (max_control_sample_fraction > 0.5) {
  warning("More than 50% of control nuclei come from one sample.")
}

cat("\nMatched design:\n")
cat("Control nuclei retained:", length(selected_control), "\n")
cat("Malignant nuclei sampled:", length(selected_malignant), "\n")
cat("Shared samples:", nrow(sample_pairing), "\n")

# -----------------------------------------------------------------------------
# RNA counts and marker-program QC
# -----------------------------------------------------------------------------

cat("\nExtracting RNA count matrix...\n")
counts <- get_rna_counts(patient_object, assay_name = "RNA")
if (!identical(colnames(counts), object_cells)) {
  counts <- counts[, object_cells, drop = FALSE]
}

missing_targets <- setdiff(TARGET_GENES, rownames(counts))
if (length(missing_targets) > 0) {
  stop("Target genes absent from RNA counts: ", paste(missing_targets, collapse = ", "))
}

selected_all <- c(selected_control, selected_malignant)
selected_counts <- counts[, selected_all, drop = FALSE]

marker_sets <- list(
  normal_mature_muscle = c(
    "TNNT2", "TNNT3", "TNNI1", "TNNI2", "NEB", "ACTN2",
    "CKM", "MYH2", "MYH7", "DES"
  ),
  malignant_myogenic = c(
    "PAX3", "PAX7", "MYF5", "MYOD1", "MYOG", "MEOX2", "MYH3", "MYH8"
  ),
  immune = c("PTPRC", "LST1", "TYROBP", "FCER1G", "CD3D", "NKG7", "CD79A"),
  endothelial = c("PECAM1", "VWF", "KDR", "EMCN", "ENG"),
  fibroblast_stromal = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL6A1")
)

marker_genes <- unique(intersect(unlist(marker_sets), rownames(selected_counts)))
selected_library_size <- Matrix::colSums(selected_counts)
selected_library_size[selected_library_size <= 0] <- 1

if (length(marker_genes) > 0) {
  marker_norm <- selected_counts[marker_genes, , drop = FALSE] %*%
    Matrix::Diagonal(x = 10000 / selected_library_size)
  marker_norm@x <- log1p(marker_norm@x)

  for (score_name in names(marker_sets)) {
    genes_use <- intersect(marker_sets[[score_name]], rownames(marker_norm))
    score <- if (length(genes_use) > 0) {
      Matrix::colMeans(marker_norm[genes_use, , drop = FALSE])
    } else {
      rep(NA_real_, ncol(marker_norm))
    }

    score_map <- setNames(score, colnames(marker_norm))
    metadata_dt[, (paste0("score_", score_name)) := score_map[cell]]
  }
} else {
  for (score_name in names(marker_sets)) {
    metadata_dt[, (paste0("score_", score_name)) := NA_real_]
  }
}

cell_manifest <- rbind(
  metadata_dt[cell %in% selected_control, .(
    cell,
    context = "normal_muscle_control",
    Step04R2_final_class,
    analysis_sample,
    analysis_cluster,
    inferCNV_score = inferCNV_score_for_QC,
    score_normal_mature_muscle,
    score_malignant_myogenic,
    score_immune,
    score_endothelial,
    score_fibroblast_stromal
  )],
  metadata_dt[cell %in% selected_malignant, .(
    cell,
    context = "malignant_matched",
    Step04R2_final_class,
    analysis_sample,
    analysis_cluster,
    inferCNV_score = inferCNV_score_for_QC,
    score_normal_mature_muscle,
    score_malignant_myogenic,
    score_immune,
    score_endothelial,
    score_fibroblast_stromal
  )]
)

setorder(cell_manifest, context, analysis_sample, cell)
fwrite(cell_manifest, file.path(TAB_DIR, "matched_cell_manifest.tsv.gz"), sep = "\t")

context_qc <- cell_manifest[, .(
  n_nuclei = .N,
  n_samples = uniqueN(analysis_sample),
  largest_sample_fraction = max(table(analysis_sample)) / .N,
  median_inferCNV_score = safe_median(inferCNV_score),
  mean_normal_mature_muscle_score = safe_mean(score_normal_mature_muscle),
  mean_malignant_myogenic_score = safe_mean(score_malignant_myogenic),
  mean_immune_score = safe_mean(score_immune),
  mean_endothelial_score = safe_mean(score_endothelial),
  mean_fibroblast_stromal_score = safe_mean(score_fibroblast_stromal)
), by = context]

fwrite(context_qc, file.path(TAB_DIR, "context_marker_CNV_summary.tsv"), sep = "\t")
cat("\nContext marker/CNV summary:\n")
print(context_qc)

# -----------------------------------------------------------------------------
# EGFR/ERBB2 target-expression QC
# -----------------------------------------------------------------------------

target_summary <- rbindlist(lapply(
  c("normal_muscle_control", "malignant_matched"),
  function(context_name) {
    cells_use <- cell_manifest[context == context_name, cell]
    target_matrix <- counts[TARGET_GENES, cells_use, drop = FALSE]

    data.table(
      context = context_name,
      gene = TARGET_GENES,
      positive_cells = Matrix::rowSums(target_matrix > 0),
      total_cells = ncol(target_matrix),
      positive_fraction = Matrix::rowMeans(target_matrix > 0),
      total_raw_counts = Matrix::rowSums(target_matrix)
    )
  }
))

target_summary[, pass_detection :=
  positive_cells >= MIN_TARGET_POS_CELLS &
    positive_fraction >= MIN_TARGET_POS_FRAC
]

fwrite(
  target_summary,
  file.path(TAB_DIR, "EGFR_ERBB2_target_detection_QC.tsv"),
  sep = "\t"
)

cat("\nEGFR/ERBB2 target QC:\n")
print(target_summary)

failed_target_qc <- target_summary[pass_detection == FALSE]
if (nrow(failed_target_qc) > 0 && ALLOW_LOW_TARGET != 1L) {
  stop(
    "Target-expression QC failed:\n",
    paste(
      paste0(
        failed_target_qc$context, " / ", failed_target_qc$gene,
        ": positive cells=", failed_target_qc$positive_cells,
        ", fraction=", signif(failed_target_qc$positive_fraction, 4)
      ),
      collapse = "\n"
    ),
    "\nSet ALLOW_LOW_TARGET=1 only for an explicitly exploratory run."
  )
}

# -----------------------------------------------------------------------------
# Save slim RNA-only Seurat objects for downstream GRN construction
# -----------------------------------------------------------------------------

make_slim_object <- function(cells_use, context_name) {
  counts_use <- counts[, cells_use, drop = FALSE]
  meta_use <- patient_object@meta.data[cells_use, , drop = FALSE]
  manifest_use <- cell_manifest[match(cells_use, cell)]

  if (!identical(manifest_use$cell, cells_use)) {
    stop("Metadata alignment failed for context: ", context_name)
  }

  meta_use$Step04R2_final_class <- manifest_use$Step04R2_final_class
  meta_use$analysis_context <- context_name
  meta_use$analysis_sample <- manifest_use$analysis_sample
  meta_use$analysis_cluster <- manifest_use$analysis_cluster
  meta_use$inferCNV_score_for_QC <- manifest_use$inferCNV_score
  meta_use$score_normal_mature_muscle <- manifest_use$score_normal_mature_muscle
  meta_use$score_malignant_myogenic <- manifest_use$score_malignant_myogenic
  meta_use$score_immune <- manifest_use$score_immune
  meta_use$score_endothelial <- manifest_use$score_endothelial
  meta_use$score_fibroblast_stromal <- manifest_use$score_fibroblast_stromal
  rownames(meta_use) <- cells_use

  CreateSeuratObject(
    counts = counts_use,
    project = context_name,
    meta.data = meta_use,
    min.cells = 0,
    min.features = 0
  )
}

cat("\nCreating slim RNA-only matched objects...\n")
control_object <- make_slim_object(selected_control, "normal_muscle_control")
malignant_object <- make_slim_object(selected_malignant, "malignant_matched")

saveRDS(
  control_object,
  file.path(OBJ_DIR, "normal_muscle_control_matched.rds"),
  compress = FALSE
)

saveRDS(
  malignant_object,
  file.path(OBJ_DIR, "malignant_matched.rds"),
  compress = FALSE
)

cat("Saved control object:", ncol(control_object), "nuclei\n")
cat("Saved malignant object:", ncol(malignant_object), "nuclei\n")

# -----------------------------------------------------------------------------
# Summary tables
# -----------------------------------------------------------------------------

class_by_sample <- metadata_dt[, .N, by = .(analysis_sample, Step04R2_final_class)]
setorder(class_by_sample, analysis_sample, -N)
fwrite(class_by_sample, file.path(TAB_DIR, "Step04R2_final_class_by_sample.tsv"), sep = "\t")

if (!all(is.na(metadata_dt$analysis_cluster))) {
  class_by_cluster <- metadata_dt[, .N, by = .(analysis_cluster, Step04R2_final_class)]
  setorder(class_by_cluster, analysis_cluster, -N)
  fwrite(class_by_cluster, file.path(TAB_DIR, "Step04R2_final_class_by_cluster.tsv"), sep = "\t")
}

decision <- data.table(
  item = c(
    "control_definition",
    "malignant_definition",
    "TME_handling",
    "ambiguous_handling",
    "secondary_CNV_filter",
    "control_origin",
    "healthy_donor_control",
    "within_sample_matching",
    "all_Step04R2_control_cells_retained",
    "n_control_selected",
    "n_malignant_selected",
    "n_shared_samples",
    "minimum_target_positive_cells",
    "minimum_target_positive_fraction",
    "random_seed"
  ),
  value = c(
    paste0("Step04R2_final_class == ", CONTROL_CLASS),
    paste0("Step04R2_final_class == ", MALIGNANT_CLASS),
    paste0(TME_CLASS, " excluded from the main control analysis"),
    paste0(AMBIGUOUS_CLASS, " excluded"),
    "FALSE",
    "internal normal-muscle-like non-malignant nuclei from RMS tumour samples",
    "FALSE",
    "TRUE",
    "TRUE",
    length(selected_control),
    length(selected_malignant),
    nrow(sample_pairing),
    MIN_TARGET_POS_CELLS,
    MIN_TARGET_POS_FRAC,
    RANDOM_SEED
  )
)

fwrite(decision, file.path(TAB_DIR, "control_definition_decision.tsv"), sep = "\t")

# -----------------------------------------------------------------------------
# QC plots
# -----------------------------------------------------------------------------

sample_plot_dt <- cell_manifest[, .N, by = .(context, analysis_sample)]

p_sample <- ggplot(sample_plot_dt, aes(x = analysis_sample, y = N, fill = context)) +
  geom_col(position = "dodge", width = 0.75) +
  theme_classic(base_size = 12) +
  labs(
    title = "Within-sample matched control and malignant nuclei",
    x = "Sample",
    y = "Selected nuclei",
    fill = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top"
  )

ggsave(file.path(FIG_DIR, "paired_sample_composition.png"), p_sample, width = 9, height = 5, dpi = 450)
ggsave(file.path(FIG_DIR, "paired_sample_composition.pdf"), p_sample, width = 9, height = 5)

p_target <- ggplot(
  target_summary,
  aes(x = gene, y = positive_fraction * 100, fill = context)
) +
  geom_col(position = "dodge", width = 0.72) +
  geom_hline(
    yintercept = MIN_TARGET_POS_FRAC * 100,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  theme_classic(base_size = 12) +
  labs(
    title = "EGFR/ERBB2 detection in matched contexts",
    x = NULL,
    y = "Nuclei with detectable expression (%)",
    fill = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text = element_text(color = "black"),
    legend.position = "top"
  )

ggsave(file.path(FIG_DIR, "EGFR_ERBB2_target_detection.png"), p_target, width = 6.5, height = 4.7, dpi = 450)
ggsave(file.path(FIG_DIR, "EGFR_ERBB2_target_detection.pdf"), p_target, width = 6.5, height = 4.7)

if (any(is.finite(cell_manifest$inferCNV_score))) {
  p_cnv <- ggplot(
    cell_manifest[is.finite(inferCNV_score)],
    aes(x = context, y = inferCNV_score, fill = context)
  ) +
    geom_violin(scale = "width", linewidth = 0.25) +
    geom_boxplot(width = 0.12, outlier.size = 0.25, fill = "white", linewidth = 0.25) +
    theme_classic(base_size = 12) +
    labs(
      title = "inferCNV score used as descriptive QC only",
      subtitle = "No secondary CNV threshold was applied",
      x = NULL,
      y = "inferCNV score"
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      axis.text = element_text(color = "black"),
      legend.position = "none"
    )

  ggsave(file.path(FIG_DIR, "inferCNV_descriptive_QC.png"), p_cnv, width = 6, height = 4.8, dpi = 450)
  ggsave(file.path(FIG_DIR, "inferCNV_descriptive_QC.pdf"), p_cnv, width = 6, height = 4.8)
}

marker_long <- melt(
  cell_manifest[, .(
    context,
    score_normal_mature_muscle,
    score_malignant_myogenic,
    score_immune,
    score_endothelial,
    score_fibroblast_stromal
  )],
  id.vars = "context",
  variable.name = "marker_program",
  value.name = "score"
)

marker_long[, marker_program := factor(
  marker_program,
  levels = c(
    "score_normal_mature_muscle",
    "score_malignant_myogenic",
    "score_immune",
    "score_endothelial",
    "score_fibroblast_stromal"
  ),
  labels = c(
    "Normal mature muscle",
    "Malignant myogenic",
    "Immune",
    "Endothelial",
    "Fibroblast/stromal"
  )
)]

p_marker <- ggplot(
  marker_long[is.finite(score)],
  aes(x = marker_program, y = score, fill = context)
) +
  geom_boxplot(outlier.size = 0.15, linewidth = 0.25) +
  theme_classic(base_size = 11) +
  labs(
    title = "Marker-program QC of matched contexts",
    x = NULL,
    y = "Mean log-normalized marker score",
    fill = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 35, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top"
  )

ggsave(file.path(FIG_DIR, "context_marker_program_QC.png"), p_marker, width = 9, height = 5.2, dpi = 450)
ggsave(file.path(FIG_DIR, "context_marker_program_QC.pdf"), p_marker, width = 9, height = 5.2)

# -----------------------------------------------------------------------------
# Reproducibility and scope
# -----------------------------------------------------------------------------

capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

writeLines(
  c(
    "Control definition",
    paste0("Step04R2_final_class == ", CONTROL_CLASS),
    "",
    "Malignant definition",
    paste0("Step04R2_final_class == ", MALIGNANT_CLASS),
    "",
    "Critical methodological statement",
    "No secondary inferCNV threshold was applied after Step04R2_final_class assignment.",
    "",
    "Interpretation",
    paste0(
      "The control represents internal normal-muscle-like non-malignant nuclei ",
      "from RMS tumour samples, not healthy-donor normal muscle."
    ),
    "",
    "Excluded classes",
    TME_CLASS,
    AMBIGUOUS_CLASS
  ),
  file.path(OUT_DIR, "analysis_scope_and_interpretation.txt")
)

cat("\n============================================================\n")
cat("Control definition completed successfully.\n")
cat("Control class:", CONTROL_CLASS, "\n")
cat("Control nuclei:", length(selected_control), "\n")
cat("Matched malignant nuclei:", length(selected_malignant), "\n")
cat("Shared samples:", nrow(sample_pairing), "\n")
cat("Secondary CNV filtering: FALSE\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("Finish:", as.character(Sys.time()), "\n")
cat("============================================================\n")

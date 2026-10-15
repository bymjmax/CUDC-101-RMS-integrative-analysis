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

state_col <- CFG$development$state_column
step05_file <- file.path(CFG$paths$objects, "patient_snRNA_malignant_only_Step05_integrated_clustered_FINAL.rds")
verified_rds <- CFG$development$verified_rds
annotation_file <- CFG$development$annotation_file

source_type <- NULL
source_path <- NULL

if (nzchar(verified_rds)) {
  assert_file(verified_rds, "Verified Step06 developmental-state RDS")
  object <- readRDS(verified_rds)
  source_type <- "verified_step06_rds"
  source_path <- normalizePath(verified_rds, winslash = "/", mustWork = TRUE)

  if (file.exists(step05_file)) {
    step05 <- readRDS(step05_file)
    if (!setequal(Cells(step05), Cells(object))) {
      stop("Verified Step06 object and local Step05 object do not contain the same cell set.")
    }
    rm(step05)
  }
} else {
  assert_file(step05_file, "Step05 malignant-only integrated object")
  assert_file(
    annotation_file,
    paste0(
      "Developmental-state annotation table. The derivation script was not present in the uploaded source set; ",
      "provide RMS_DEVELOPMENTAL_RDS or RMS_DEVELOPMENTAL_ANNOTATIONS"
    )
  )
  object <- readRDS(step05_file)
  annotation <- fread(annotation_file)
  assert_columns(annotation, c("cell", state_col), "Developmental-state annotation table")
  annotation[, cell := as.character(cell)]
  if (anyDuplicated(annotation$cell)) stop("Developmental-state annotation table contains duplicated cell IDs.")

  missing_annotation <- setdiff(Cells(object), annotation$cell)
  extra_annotation <- setdiff(annotation$cell, Cells(object))
  if (length(missing_annotation) || length(extra_annotation)) {
    stop(
      "Developmental-state table must match the Step05 cell set exactly. Missing: ",
      length(missing_annotation), "; extra: ", length(extra_annotation), "."
    )
  }
  state_map <- setNames(annotation[[state_col]], annotation$cell)
  object[[state_col]] <- state_map[Cells(object)]
  source_type <- "cell_level_annotation_table"
  source_path <- normalizePath(annotation_file, winslash = "/", mustWork = TRUE)
}

if (!state_col %in% colnames(object@meta.data)) {
  stop("The selected input does not contain metadata column '", state_col, "'.")
}

raw_state <- as.character(object@meta.data[[state_col]])
normalized_state <- normalize_developmental_state(raw_state)
unknown <- sort(unique(raw_state[is.na(normalized_state) & !is.na(raw_state) & nzchar(trimws(raw_state))]))
if (length(unknown)) {
  stop("Unknown developmental-state labels: ", paste(unknown, collapse = ", "))
}
if (anyNA(normalized_state)) stop("Some malignant nuclei do not have a developmental-state label.")
if (!all(normalized_state %in% CFG$development$allowed_states)) stop("State normalization produced unsupported values.")

object[[state_col]] <- factor(normalized_state, levels = CFG$development$allowed_states)
state_counts <- as.data.table(table(developmental_state_final = object@meta.data[[state_col]]))
setnames(state_counts, "N", "n_nuclei")
if (any(state_counts$n_nuclei == 0L)) {
  stop("At least one expected developmental state has zero nuclei.")
}

sample_col <- CFG$balance$sample_column
if (!sample_col %in% colnames(object@meta.data)) {
  stop("Configured balance sample column is absent: ", sample_col)
}
state_by_sample <- as.data.table(table(
  sample = object@meta.data[[sample_col]],
  developmental_state_final = object@meta.data[[state_col]]
))
setnames(state_by_sample, "N", "n_nuclei")

fwrite(state_counts, file.path(CFG$paths$tables, "patient_snRNA_Step06_developmental_state_counts.tsv"), sep = "\t")
fwrite(state_by_sample, file.path(CFG$paths$tables, "patient_snRNA_Step06_developmental_state_by_sample.tsv"), sep = "\t")
fwrite(
  data.table(
    annotation_source_type = source_type,
    annotation_source_path = source_path,
    state_column = state_col,
    n_cells = ncol(object),
    n_samples = uniqueN(object@meta.data[[sample_col]]),
    validation = "exact_cell_set_and_four_allowed_labels"
  ),
  file.path(CFG$paths$tables, "patient_snRNA_Step06_annotation_provenance.tsv"),
  sep = "\t"
)

reduction <- choose_reduction(object)
if (!is.na(reduction)) {
  state_cols <- c(
    Mesoderm_like = "#D73027",
    Progenitor_myoblast = "#FC8D59",
    Myocyte_myotube = "#4575B4",
    Late_myocyte = "#313695"
  )
  p <- DimPlot(
    object,
    reduction = reduction,
    group.by = state_col,
    cols = state_cols,
    pt.size = 0.25,
    shuffle = TRUE,
    raster = TRUE
  ) + ggtitle("Malignant RMS developmental states") + theme_classic(base_size = 12)
  save_plot_pair(p, file.path(CFG$paths$figures, "patient_snRNA_Step06_UMAP_developmental_state_final"), 7, 5.5)
}

output_file <- file.path(CFG$paths$objects, "patient_snRNA_malignant_only_Step06_developmental_state_final.rds")
atomic_save_rds(object, output_file)
write_session_info(file.path(CFG$paths$logs, "Step09_developmental_state_import_sessionInfo.txt"))
cat("Step 09 complete. Validated developmental-state counts:\n")
print(state_counts)


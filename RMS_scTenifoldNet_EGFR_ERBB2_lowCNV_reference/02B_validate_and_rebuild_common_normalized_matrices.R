#!/usr/bin/env Rscript

# =============================================================================
# 02B_validate_and_rebuild_common_normalized_matrices.R
#
# Purpose
# -------
# Validate the four Step-02 common-input matrices and rebuild both normalized
# matrices directly from the validated count matrices.
#
# This script:
#   1. does not alter the selected cells;
#   2. does not alter the 1,502-gene common universe;
#   3. does not re-read the full 8.1-GB Seurat object;
#   4. preserves row and column names explicitly;
#   5. validates the saved RDS files by reading them back.
# =============================================================================

options(stringsAsFactors = FALSE)

if (!requireNamespace("Matrix", quietly = TRUE)) {
  stop("The Matrix package is required.")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("The data.table package is required.")
}

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})

PROJECT_ROOT <- Sys.getenv(
  "PROJECT_ROOT",
  unset = "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260714 scTenifoldKnk_control"
)

RESULT_DIR <- Sys.getenv(
  "RESULT_DIR",
  unset = file.path(PROJECT_ROOT, "result")
)

MATRIX_DIR <- file.path(
  RESULT_DIR,
  "02_common_inputs",
  "matrices"
)

TABLE_DIR <- file.path(
  RESULT_DIR,
  "02_common_inputs",
  "tables"
)

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

CONTROL_COUNTS_FILE <- file.path(
  MATRIX_DIR,
  "normal_muscle_control_counts_common.rds"
)

MALIGNANT_COUNTS_FILE <- file.path(
  MATRIX_DIR,
  "malignant_matched_counts_common.rds"
)

CONTROL_NORM_FILE <- file.path(
  MATRIX_DIR,
  "normal_muscle_control_log_normalized_common.rds"
)

MALIGNANT_NORM_FILE <- file.path(
  MATRIX_DIR,
  "malignant_matched_log_normalized_common.rds"
)

required_files <- c(
  CONTROL_COUNTS_FILE,
  MALIGNANT_COUNTS_FILE
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {
  stop(
    "Required count-matrix files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

validate_matrix <- function(
    x,
    object_name,
    require_targets = TRUE) {

  dimensions <- dim(x)

  if (
    is.null(dimensions) ||
      length(dimensions) != 2L
  ) {
    stop(
      object_name,
      " is not a valid two-dimensional matrix. ",
      "Class: ",
      paste(class(x), collapse = "/")
    )
  }

  if (
    dimensions[1] <= 0L ||
      dimensions[2] <= 0L
  ) {
    stop(
      object_name,
      " has invalid dimensions: ",
      paste(dimensions, collapse = " x ")
    )
  }

  if (
    is.null(rownames(x)) ||
      length(rownames(x)) != dimensions[1]
  ) {
    stop(
      object_name,
      " has missing or invalid row names."
    )
  }

  if (
    is.null(colnames(x)) ||
      length(colnames(x)) != dimensions[2]
  ) {
    stop(
      object_name,
      " has missing or invalid column names."
    )
  }

  if (anyDuplicated(rownames(x)) > 0) {
    stop(object_name, " has duplicated gene names.")
  }

  if (anyDuplicated(colnames(x)) > 0) {
    stop(object_name, " has duplicated cell names.")
  }

  if (
    require_targets &&
      !all(c("EGFR", "ERBB2") %in% rownames(x))
  ) {
    stop(
      object_name,
      " does not contain both EGFR and ERBB2."
    )
  }

  invisible(TRUE)
}

log_normalize_sparse <- function(
    count_matrix,
    scale_factor = 10000) {

  validate_matrix(
    count_matrix,
    "count_matrix"
  )

  original_dimnames <- dimnames(count_matrix)

  library_size <- Matrix::colSums(
    count_matrix
  )

  library_size[
    !is.finite(library_size) |
      library_size <= 0
  ] <- 1

  normalized <- count_matrix %*%
    Matrix::Diagonal(
      x = scale_factor / library_size
    )

  normalized@x <- log1p(
    normalized@x
  )

  dimnames(normalized) <-
    original_dimnames

  validate_matrix(
    normalized,
    "normalized_matrix"
  )

  if (
    !identical(
      rownames(normalized),
      rownames(count_matrix)
    ) ||
      !identical(
        colnames(normalized),
        colnames(count_matrix)
      )
  ) {
    stop(
      "Normalized matrix dimnames do not match ",
      "the source count matrix."
    )
  }

  if (
    anyNA(normalized@x) ||
      any(!is.finite(normalized@x))
  ) {
    stop(
      "Normalized matrix contains non-finite values."
    )
  }

  normalized
}

make_summary <- function(
    x,
    object_name,
    file_path) {

  dimensions <- dim(x)

  data.table(
    object = object_name,
    class = paste(
      class(x),
      collapse = "/"
    ),
    n_genes = dimensions[1],
    n_cells = dimensions[2],
    rownames_present =
      !is.null(rownames(x)),
    colnames_present =
      !is.null(colnames(x)),
    duplicated_genes =
      anyDuplicated(rownames(x)),
    duplicated_cells =
      anyDuplicated(colnames(x)),
    EGFR_present =
      "EGFR" %in% rownames(x),
    ERBB2_present =
      "ERBB2" %in% rownames(x),
    file_size_bytes =
      file.info(file_path)$size
  )
}

cat("Reading validated count matrices...\n")

control_counts <- readRDS(
  CONTROL_COUNTS_FILE
)

malignant_counts <- readRDS(
  MALIGNANT_COUNTS_FILE
)

validate_matrix(
  control_counts,
  "control_counts"
)

validate_matrix(
  malignant_counts,
  "malignant_counts"
)

if (
  !identical(
    rownames(control_counts),
    rownames(malignant_counts)
  )
) {
  stop(
    "Control and malignant count matrices ",
    "do not use the same ordered gene universe."
  )
}

if (
  nrow(control_counts) != 1502L
) {
  warning(
    "Observed network-gene count is ",
    nrow(control_counts),
    ", not 1,502."
  )
}

if (
  ncol(control_counts) != 712L ||
    ncol(malignant_counts) != 712L
) {
  warning(
    "Observed cell counts differ from the expected ",
    "712 control and 712 malignant nuclei."
  )
}

cat(
  "Control counts:",
  nrow(control_counts),
  "genes x",
  ncol(control_counts),
  "cells\n"
)

cat(
  "Malignant counts:",
  nrow(malignant_counts),
  "genes x",
  ncol(malignant_counts),
  "cells\n"
)

cat("Rebuilding normalized matrices from count matrices...\n")

control_norm <- log_normalize_sparse(
  control_counts
)

malignant_norm <- log_normalize_sparse(
  malignant_counts
)

timestamp <- format(
  Sys.time(),
  "%Y%m%d_%H%M%S"
)

for (path in c(
  CONTROL_NORM_FILE,
  MALIGNANT_NORM_FILE
)) {
  if (file.exists(path)) {
    backup_path <- paste0(
      path,
      ".before_02B_",
      timestamp
    )

    copied <- file.copy(
      path,
      backup_path,
      overwrite = FALSE
    )

    if (!copied) {
      stop(
        "Failed to back up existing file:\n",
        path
      )
    }
  }
}

saveRDS(
  control_norm,
  CONTROL_NORM_FILE,
  compress = TRUE
)

saveRDS(
  malignant_norm,
  MALIGNANT_NORM_FILE,
  compress = TRUE
)

cat("Reading saved normalized matrices back for validation...\n")

control_norm_check <- readRDS(
  CONTROL_NORM_FILE
)

malignant_norm_check <- readRDS(
  MALIGNANT_NORM_FILE
)

validate_matrix(
  control_norm_check,
  "control_norm_check"
)

validate_matrix(
  malignant_norm_check,
  "malignant_norm_check"
)

stopifnot(
  identical(
    dim(control_norm_check),
    dim(control_counts)
  ),
  identical(
    dim(malignant_norm_check),
    dim(malignant_counts)
  ),
  identical(
    rownames(control_norm_check),
    rownames(control_counts)
  ),
  identical(
    rownames(malignant_norm_check),
    rownames(malignant_counts)
  ),
  identical(
    colnames(control_norm_check),
    colnames(control_counts)
  ),
  identical(
    colnames(malignant_norm_check),
    colnames(malignant_counts)
  ),
  identical(
    rownames(control_norm_check),
    rownames(malignant_norm_check)
  )
)

summary_dt <- rbindlist(
  list(
    make_summary(
      control_counts,
      "control_counts",
      CONTROL_COUNTS_FILE
    ),
    make_summary(
      malignant_counts,
      "malignant_counts",
      MALIGNANT_COUNTS_FILE
    ),
    make_summary(
      control_norm_check,
      "control_log_normalized",
      CONTROL_NORM_FILE
    ),
    make_summary(
      malignant_norm_check,
      "malignant_log_normalized",
      MALIGNANT_NORM_FILE
    )
  )
)

fwrite(
  summary_dt,
  file.path(
    TABLE_DIR,
    "common_input_matrix_validation_after_02B.tsv"
  ),
  sep = "\t"
)

capture.output(
  sessionInfo(),
  file = file.path(
    RESULT_DIR,
    "02_common_inputs",
    "sessionInfo_02B.txt"
  )
)

cat("\nValidation summary:\n")
print(summary_dt)

cat("\n============================================================\n")
cat("Step 02B completed successfully.\n")
cat(
  "Control normalized dimensions:",
  nrow(control_norm_check),
  "x",
  ncol(control_norm_check),
  "\n"
)
cat(
  "Malignant normalized dimensions:",
  nrow(malignant_norm_check),
  "x",
  ncol(malignant_norm_check),
  "\n"
)
cat(
  "Same ordered gene universe:",
  identical(
    rownames(control_norm_check),
    rownames(malignant_norm_check)
  ),
  "\n"
)
cat(
  "EGFR/ERBB2 retained:",
  all(
    c("EGFR", "ERBB2") %in%
      rownames(control_norm_check)
  ),
  "\n"
)
cat("============================================================\n")

# ============================================================
# Figure 4 input check: developmental-state + KO/OE readiness
# Project: RMS EGFR/ERBB2 virtual perturbation
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
})

PROJECT_DIR <- Sys.getenv(
  "PROJECT_DIR",
  "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260703 data"
)

INPUT_RDS <- Sys.getenv(
  "FIG4_INPUT_RDS",
  file.path(PROJECT_DIR, "scTenifoldKnk/data/patient_snRNA_18samples_Step04D_perturbation_slim_grouped.rds")
)

OUT_DIR <- Sys.getenv(
  "FIG4_OUT_DIR",
  file.path(PROJECT_DIR, "scTenifoldKnk/result/Figure4_developmental_KO_OE")
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
QC_DIR <- file.path(OUT_DIR, "00_input_check")
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

cat("PROJECT_DIR:", PROJECT_DIR, "\n")
cat("INPUT_RDS:", INPUT_RDS, "\n")
cat("OUT_DIR:", OUT_DIR, "\n\n")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS)
}

required_pkgs <- c("Seurat", "SeuratObject", "Matrix", "data.table", "ggplot2")
optional_pkgs <- c("scTenifoldNet", "scTenifoldKnk", "ggrepel", "MASS")

pkg_dt <- data.table(
  package = c(required_pkgs, optional_pkgs),
  required_for = c(rep("object/developmental-state/input", length(required_pkgs)),
                   rep("KO/OE virtual perturbation", length(optional_pkgs))),
  installed = vapply(c(required_pkgs, optional_pkgs), requireNamespace, logical(1), quietly = TRUE)
)
fwrite(pkg_dt, file.path(QC_DIR, "package_check.tsv"), sep = "\t")
print(pkg_dt)

if (any(!pkg_dt[package %in% required_pkgs, installed])) {
  stop("Required package missing: ", paste(pkg_dt[package %in% required_pkgs & !installed, package], collapse = ", "))
}

cat("\nReading Seurat object...\n")
obj <- readRDS(INPUT_RDS)

if (!inherits(obj, "Seurat")) {
  stop("Input object is not a Seurat object.")
}

cat("\nObject class:\n")
print(class(obj))
cat("Cells:", ncol(obj), "\n")
cat("Genes:", nrow(obj), "\n")
cat("Assays:", paste(Assays(obj), collapse = ", "), "\n")
cat("Reductions:", paste(Reductions(obj), collapse = ", "), "\n")

metadata_cols <- data.table(
  column_index = seq_along(colnames(obj@meta.data)),
  column_name = colnames(obj@meta.data),
  class = vapply(obj@meta.data, function(x) paste(class(x), collapse = ";"), character(1)),
  n_non_missing = vapply(obj@meta.data, function(x) sum(!is.na(x)), integer(1)),
  n_unique_non_missing = vapply(obj@meta.data, function(x) length(unique(x[!is.na(x)])), integer(1))
)
fwrite(metadata_cols, file.path(QC_DIR, "metadata_columns.tsv"), sep = "\t")

important_cols <- c(
  "orig.ident", "sample_id", "original_id", "seurat_clusters",
  "malignancy_status", "developmental_state_final", "analysis_group"
)
important_dt <- data.table(
  item = important_cols,
  present = important_cols %in% colnames(obj@meta.data)
)

DefaultAssay(obj) <- "RNA"
targets <- c("EGFR", "ERBB2")
target_dt <- data.table(
  gene = targets,
  present_in_RNA = targets %in% rownames(obj)
)

layer_info <- tryCatch({
  if (inherits(obj[["RNA"]], "Assay5")) {
    paste(SeuratObject::Layers(obj[["RNA"]]), collapse = ";")
  } else {
    "Assay-v3-or-v4"
  }
}, error = function(e) paste("Layer check failed:", conditionMessage(e)))

summary_dt <- data.table(
  item = c("n_cells", "n_genes", "RNA_layers", "has_reductions"),
  value = c(ncol(obj), nrow(obj), layer_info, length(Reductions(obj)) > 0)
)

if ("malignancy_status" %in% colnames(obj@meta.data)) {
  mal_dt <- as.data.table(table(obj$malignancy_status, useNA = "ifany"))
  setnames(mal_dt, c("malignancy_status", "n_nuclei"))
  fwrite(mal_dt, file.path(QC_DIR, "malignancy_status_counts.tsv"), sep = "\t")
  print(mal_dt)
}

if ("developmental_state_final" %in% colnames(obj@meta.data)) {
  state_dt <- as.data.table(table(obj$developmental_state_final, useNA = "ifany"))
  setnames(state_dt, c("developmental_state_final", "n_nuclei"))
  fwrite(state_dt, file.path(QC_DIR, "developmental_state_counts.tsv"), sep = "\t")
  print(state_dt)
}

fwrite(important_dt, file.path(QC_DIR, "important_metadata_presence.tsv"), sep = "\t")
fwrite(target_dt, file.path(QC_DIR, "target_gene_presence.tsv"), sep = "\t")
fwrite(summary_dt, file.path(QC_DIR, "object_summary.tsv"), sep = "\t")

cat("\nImportant metadata presence:\n")
print(important_dt)
cat("\nTarget-gene presence:\n")
print(target_dt)
cat("\nObject summary:\n")
print(summary_dt)

pass_all_malignant_KO <- all(c("malignancy_status", "sample_id", "original_id") %in% colnames(obj@meta.data)) &&
  all(target_dt$present_in_RNA)

pass_complete_dev_state <- "developmental_state_final" %in% colnames(obj@meta.data)
pass_KO_OE_packages <- all(pkg_dt[package %in% c("scTenifoldNet", "MASS", "ggrepel"), installed])

readiness_dt <- data.table(
  check = c(
    "All malignant EGFR/ERBB2 KO input",
    "Developmental-state-specific analysis",
    "KO/OE package environment"
  ),
  passed = c(pass_all_malignant_KO, pass_complete_dev_state, pass_KO_OE_packages),
  interpretation = c(
    "Requires malignancy_status, sample identifiers, and EGFR/ERBB2 in RNA counts.",
    "Requires developmental_state_final; if absent, run 01_build_Figure4_developmental_state_and_inputs.R.",
    "Requires scTenifoldNet, MASS, ggrepel for virtual perturbation scripts."
  )
)
fwrite(readiness_dt, file.path(QC_DIR, "Figure4_readiness_summary.tsv"), sep = "\t")
cat("\nFigure 4 readiness summary:\n")
print(readiness_dt)

capture.output(sessionInfo(), file = file.path(QC_DIR, "sessionInfo.txt"))
cat("\nDONE. Input check output:", QC_DIR, "\n")

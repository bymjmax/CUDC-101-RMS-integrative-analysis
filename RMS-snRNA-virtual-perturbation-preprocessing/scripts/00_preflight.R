#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE)
} else {
  normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
}
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

ensure_output_dirs(CFG)

required <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table", "ggplot2", "patchwork",
  "SingleR", "celldex", "SummarizedExperiment", "infercnv"
)

package_table <- data.table::rbindlist(lapply(required, function(pkg) {
  installed <- requireNamespace(pkg, quietly = TRUE)
  data.table::data.table(
    package = pkg,
    installed = installed,
    version = if (installed) as.character(utils::packageVersion(pkg)) else NA_character_
  )
}))

data.table::fwrite(
  package_table,
  file.path(CFG$paths$tables, "preflight_package_versions.tsv"),
  sep = "\t"
)
print(package_table)

missing <- package_table[installed == FALSE, package]
if (length(missing)) {
  stop("Preflight failed; missing packages: ", paste(missing, collapse = ", "))
}

assert_file(CFG$metadata$samples, "Sample metadata")
assert_file(CFG$metadata$infercnv_references, "inferCNV reference-cluster table")
assert_file(CFG$metadata$malignancy_decisions, "Malignancy-decision table")

sample_metadata <- data.table::fread(CFG$metadata$samples)
assert_columns(
  sample_metadata,
  c("sample_id", "original_id", "modality", "analysis_role"),
  "Sample metadata"
)

if (anyDuplicated(sample_metadata$sample_id)) {
  stop("Sample metadata contains duplicated sample_id values.")
}

sn_count <- sample_metadata[analysis_role == "main_patient_snRNA_cohort", .N]
if (sn_count != CFG$balance$expected_samples) {
  stop(
    "Expected ", CFG$balance$expected_samples,
    " patient snRNA specimens but metadata contains ", sn_count, "."
  )
}

checks <- data.table::data.table(
  item = c(
    "repo_root", "raw_dir", "results_dir", "sample_metadata",
    "expected_patient_snRNA_samples", "random_seed"
  ),
  value = c(
    CFG$repo_root,
    CFG$raw_dir,
    CFG$results_dir,
    normalizePath(CFG$metadata$samples, winslash = "/", mustWork = TRUE),
    as.character(sn_count),
    as.character(CFG$seed)
  ),
  status = c(
    "OK",
    if (dir.exists(CFG$raw_dir)) "OK" else "MISSING_BEFORE_STEP01",
    "OK",
    "OK",
    "OK",
    "OK"
  )
)

data.table::fwrite(
  checks,
  file.path(CFG$paths$tables, "preflight_path_and_design_checks.tsv"),
  sep = "\t"
)
print(checks)

write_session_info(file.path(CFG$paths$logs, "preflight_sessionInfo.txt"))
cat("Preflight completed. Raw data may be added after this check if it is currently absent.\n")


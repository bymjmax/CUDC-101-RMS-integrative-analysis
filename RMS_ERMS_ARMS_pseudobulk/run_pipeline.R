#!/usr/bin/env Rscript
# GSE174376 specimen-level ARMS versus ERMS pseudobulk analysis
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script <- gsub("~+~", " ", sub("^--file=", "", file_arg), fixed = TRUE)
root <- dirname(normalizePath(script, mustWork = TRUE))
args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--help")) {
  cat("Rscript run_pipeline.R [--from-nuclei]\nPaths and plotting options: config/config.R\n")
  quit(status = 0)
}
if (length(args) && !identical(args, "--from-nuclei")) stop("Use --help for supported arguments.")
from_nuclei <- identical(args, "--from-nuclei")
source(file.path(root, "config", "config.R"), encoding = "UTF-8")
for (module in c("inputs", "models", "sensitivity", "plots", "validation")) {
  source(file.path(root, "R", paste0(module, ".R")), encoding = "UTF-8")
}
resolve <- function(path) {
  path <- path.expand(path)
  if (grepl("^(/|[A-Za-z]:|\\\\\\\\)", path)) path else file.path(root, path)
}
deps <- c("edgeR", "limma", "statmod", "data.table", "ggplot2", "ggrepel", "ragg", "systemfonts")
if (from_nuclei) deps <- c(deps, "Matrix", "SeuratObject", "R.utils")
missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "),
                          ". See scripts/install_dependencies.R")
suppressPackageStartupMessages({library(data.table); library(edgeR); library(ggplot2)})
setDTthreads(2)
set.seed(config$seed)
m <- read_sample_metadata(resolve(config$metadata))
files <- if (from_nuclei) c(config$seurat_object, config$classification) else config$counts
for (path in files) if (!file.exists(resolve(path))) stop("Missing input: ", resolve(path))
parent <- resolve(config$output)
dir.create(parent, recursive = TRUE, showWarnings = FALSE)
out <- tempfile(pattern = paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"), "_"), tmpdir = parent)
if (!dir.create(out)) stop("Cannot create output folder: ", out)
message("Output: ", out)
if (from_nuclei) {
  pb <- aggregate_nuclei(resolve(config$seurat_object), resolve(config$classification), m, out)
} else {
  pb <- align_counts(readRDS(resolve(config$counts)), m)
}
write_tsv(m, out, "sample_metadata.tsv")
specs <- list(
  primary_malignant = list(group = "malignant", samples = m, blocked = TRUE),
  sensitivity_all_cells = list(group = "all_cells", samples = m, blocked = TRUE),
  sensitivity_14_independent = list(group = "malignant", samples = m[independent_representative == 1L], blocked = FALSE),
  sensitivity_clinical_ID_exact_only = list(group = "malignant", samples = m[mapping_note == "exact_normalized_ID"], blocked = TRUE)
)
models <- list()
for (name in names(specs)) {
  message("Fitting ", name, " ...")
  spec <- specs[[name]]
  models[[name]] <- fit_subtype(pb[[spec$group]]$counts, spec$samples, spec$blocked)
  export_model(models[[name]], name, out)
}
summary_table <- rbindlist(lapply(names(models), function(n) model_summary(models[[n]], n)))
write_tsv(summary_table[analysis != "sensitivity_clinical_ID_exact_only"], out, "DE_summary.tsv")
clinical <- summary_table[analysis == "sensitivity_clinical_ID_exact_only",
                          .(analysis = "clinical_ID_exact_only", samples = ERMS_samples + ARMS_samples, donors,
                            ARMS_samples, ERMS_samples, tested_genes, ARMS_up, ERMS_up, patient_correlation)]
write_tsv(clinical, out, "clinical_ID_sensitivity_summary.tsv")
object_fields <- c("results", "expression", "metadata", "design", "correlation")
saveRDS(lapply(models[names(specs)[1:3]], function(z) z[object_fields]), file.path(out, "DE_analysis_objects.rds"))
metrics <- summarize_sensitivity(models, out)
font <- draw_diagnostics(models$primary_malignant, out, config$font, config$seed)
validate_results(pb, m, models, out)
compare_reference(out, file.path(root, "reference"))
writeLines(c("Contrast: ARMS minus ERMS", paste("Figure font:", font),
             paste("Inputs:", paste(basename(files), collapse = ", ")), capture.output(sessionInfo())),
           file.path(out, "DE_provenance.txt"))
s <- summary_table[analysis == "primary_malignant"]
writeLines(enc2utf8(c("# Results", "", "ARMS versus ERMS, BH FDR < 0.05 and |log2FC| >= 1.", "",
             sprintf("Primary malignant analysis: %d tested, %d ARMS-higher, %d ERMS-higher.",
                     s$tested_genes, s$ARMS_up, s$ERMS_up),
             sprintf("Primary DEGs significant in the same direction in both the independent-donor and exact-ID analyses: %d.",
                     as.integer(metrics["primary_DE_supported_both_sensitivities"])))), file.path(out, "RESULTS.md"))
writeLines("PASS", file.path(out, "RUN_STATUS.txt"))
message("Analysis and validation completed: ", out)

#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("infercnv", "data.table"))
ensure_output_dirs(CFG)

stage15_file <- file.path(CFG$paths$infercnv, "15_tumor_subclustersHMMi6.leiden.infercnv_obj")
assert_file(stage15_file, "inferCNV stage-15 checkpoint")
object <- readRDS(stage15_file)
if (!methods::is(object, "infercnv")) warning("Recovered object does not report class 'infercnv'; inspect it before continuing.")

output_file <- file.path(
  CFG$paths$infercnv,
  "patient_snRNA_inferCNV_object_FINAL_from_stage15_reference_10_11_14.rds"
)
atomic_save_rds(object, output_file)
data.table::fwrite(
  data.table::data.table(
    source_checkpoint = normalizePath(stage15_file, winslash = "/", mustWork = TRUE),
    checkpoint_md5 = unname(tools::md5sum(stage15_file)),
    recovered_at_utc = format(Sys.time(), tz = "UTC")
  ),
  file.path(CFG$paths$tables, "patient_snRNA_Step04A_stage15_recovery_manifest.tsv"),
  sep = "\t"
)
cat("Recovered the last successful inferCNV checkpoint: ", output_file, "\n", sep = "")


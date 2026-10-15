#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "data.table"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})
ensure_output_dirs(CFG)

input_file <- file.path(CFG$paths$objects, "RMS_01_per_sample_filtered_list.rds")
assert_file(input_file, "Filtered per-sample Seurat list")
all_objects <- readRDS(input_file)
sample_metadata <- fread(CFG$metadata$samples)

missing <- setdiff(sample_metadata$sample_id, names(all_objects))
if (length(missing)) stop("Filtered list is missing samples: ", paste(missing, collapse = ", "))

attach_metadata <- function(objects, metadata) {
  out <- objects[metadata$sample_id]
  names(out) <- metadata$sample_id
  for (sid in names(out)) {
    row <- metadata[sample_id == sid]
    for (column in setdiff(names(metadata), "sample_id")) {
      value <- row[[column]][[1L]]
      if (is.na(value)) value <- NA_character_
      out[[sid]][[column]] <- value
    }
    out[[sid]]$sample_id <- sid
    out[[sid]]$orig.ident <- sid
  }
  out
}

fresh_metadata <- sample_metadata[modality == "scRNA"]
sn_metadata <- sample_metadata[analysis_role == "main_patient_snRNA_cohort"]
if (nrow(sn_metadata) != CFG$balance$expected_samples) {
  stop("Patient snRNA metadata does not contain exactly ", CFG$balance$expected_samples, " rows.")
}

fresh_list <- attach_metadata(all_objects, fresh_metadata)
sn_list <- attach_metadata(all_objects, sn_metadata)

count_table <- function(objects, metadata) {
  rbindlist(lapply(names(objects), function(sid) {
    row <- metadata[sample_id == sid]
    data.table(
      sample_id = sid,
      original_id = row$original_id,
      modality = row$modality,
      tissue_source = row$tissue_source,
      histologic_subtype = row$histologic_subtype,
      cells_after_QC = ncol(objects[[sid]]),
      genes = nrow(objects[[sid]])
    )
  }))
}

fresh_counts <- count_table(fresh_list, fresh_metadata)
sn_counts <- count_table(sn_list, sn_metadata)

fwrite(fresh_metadata, file.path(CFG$paths$tables, "fresh_scRNA_sample_metadata.tsv"), sep = "\t")
fwrite(sn_metadata, file.path(CFG$paths$tables, "patient_snRNA_18samples_metadata.tsv"), sep = "\t")
fwrite(fresh_counts, file.path(CFG$paths$tables, "fresh_scRNA_cell_count_after_QC.tsv"), sep = "\t")
fwrite(sn_counts, file.path(CFG$paths$tables, "patient_snRNA_18samples_cell_count_after_QC.tsv"), sep = "\t")

atomic_save_rds(fresh_list, file.path(CFG$paths$objects, "fresh_scRNA_2samples_filtered_list.rds"))
atomic_save_rds(sn_list, file.path(CFG$paths$objects, "patient_snRNA_18samples_filtered_list.rds"))

cat("Step 02 complete: retained ", length(sn_list), " patient snRNA specimens and ", sum(sn_counts$cells_after_QC), " nuclei.\n", sep = "")


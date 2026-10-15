#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "data.table", "ggplot2", "patchwork"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

set.seed(CFG$seed)
ensure_output_dirs(CFG)

input_file <- file.path(CFG$paths$objects, "patient_snRNA_malignant_only_Step06_developmental_state_final.rds")
assert_file(input_file, "Step06 malignant developmental-state object")
object <- readRDS(input_file)

sample_col <- CFG$balance$sample_column
state_col <- CFG$development$state_column
assert_columns(object@meta.data, c(sample_col, state_col), "Step06 Seurat metadata")
if (anyNA(object@meta.data[[sample_col]]) || anyNA(object@meta.data[[state_col]])) {
  stop("Sample or developmental-state metadata contains NA.")
}

sample_metadata <- fread(CFG$metadata$samples)
if (sample_col == "sample_id") {
  expected_ids <- sample_metadata[analysis_role == "main_patient_snRNA_cohort", sample_id]
} else if (sample_col == "original_id") {
  expected_ids <- sample_metadata[analysis_role == "main_patient_snRNA_cohort", original_id]
} else {
  expected_ids <- sort(unique(as.character(object@meta.data[[sample_col]])))
  warning("Using a non-canonical balance column; expected IDs are inferred from the object.")
}

observed_ids <- unique(as.character(object@meta.data[[sample_col]]))
missing_samples <- setdiff(expected_ids, observed_ids)
extra_samples <- setdiff(observed_ids, expected_ids)
if (length(missing_samples) || length(extra_samples)) {
  stop(
    "Sample identities do not match the expected 18-specimen cohort. Missing: ",
    paste(missing_samples, collapse = ", "), "; extra: ", paste(extra_samples, collapse = ", ")
  )
}
if (length(expected_ids) != CFG$balance$expected_samples) {
  stop("Expected sample vector does not contain ", CFG$balance$expected_samples, " specimens.")
}

cells_in_order <- Cells(object)
sample_vector <- as.character(object@meta.data[cells_in_order, sample_col, drop = TRUE])
available <- data.table(sample = expected_ids)
available[, n_available := vapply(sample, function(sid) sum(sample_vector == sid), integer(1))]
available[, n_requested := CFG$balance$nuclei_per_sample]
available[, sufficient := n_available >= n_requested]
fwrite(available, file.path(CFG$paths$tables, "virtual_perturbation_balance_eligibility.tsv"), sep = "\t")
if (any(!available$sufficient)) {
  failed <- available[sufficient == FALSE]
  stop(
    "Insufficient malignant nuclei for exact sampling: ",
    paste0(failed$sample, " (", failed$n_available, ")", collapse = ", ")
  )
}

# A single seed is set once, and samples are processed in metadata order. Cell
# order is preserved from the verified Step06 object to reproduce the original
# sampling design as closely as possible.
selected_by_sample <- lapply(expected_ids, function(sid) {
  pool <- cells_in_order[sample_vector == sid]
  sample(pool, CFG$balance$nuclei_per_sample, replace = FALSE)
})
names(selected_by_sample) <- expected_ids
selected_cells <- unlist(selected_by_sample, use.names = FALSE)

expected_total <- CFG$balance$expected_samples * CFG$balance$nuclei_per_sample
if (length(selected_cells) != expected_total || anyDuplicated(selected_cells)) {
  stop("Balanced selection did not produce the expected unique cell count: ", expected_total)
}

balanced <- subset(object, cells = selected_cells)
balanced$virtual_perturbation_input <- TRUE
balanced$balanced_sampling_seed <- CFG$seed
balanced$balanced_n_per_sample <- CFG$balance$nuclei_per_sample

balanced_counts <- as.data.table(table(
  sample = balanced@meta.data[[sample_col]],
  developmental_state_final = balanced@meta.data[[state_col]]
))
setnames(balanced_counts, "N", "n_nuclei")
balanced_counts[, sample_total := sum(n_nuclei), by = sample]

manifest <- as.data.table(balanced@meta.data, keep.rownames = "cell")
manifest[, selection_order := match(cell, selected_cells)]
setorder(manifest, selection_order)
manifest_columns <- intersect(
  c("cell", "selection_order", sample_col, "original_id", state_col, "seurat_clusters", "inferCNV_score", "malignancy_status"),
  names(manifest)
)
fwrite(manifest[, ..manifest_columns], file.path(CFG$paths$tables, "virtual_perturbation_balanced_cell_manifest.tsv.gz"), sep = "\t")
fwrite(balanced_counts, file.path(CFG$paths$tables, "virtual_perturbation_balanced_counts_by_sample_and_state.tsv"), sep = "\t")

input_dir <- CFG$paths$perturbation_inputs
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
all_file <- file.path(input_dir, "All_malignant_balanced_Seurat_object.rds")
atomic_save_rds(balanced, all_file)

state_outputs <- rbindlist(lapply(CFG$development$allowed_states, function(state) {
  cells <- Cells(balanced)[as.character(balanced@meta.data[[state_col]]) == state]
  if (!length(cells)) stop("No balanced nuclei remain for state: ", state)
  state_object <- subset(balanced, cells = cells)
  output <- file.path(input_dir, paste0(state, "_balanced_Seurat_object.rds"))
  atomic_save_rds(state_object, output)
  data.table(
    context = state,
    output_file = output,
    n_nuclei = ncol(state_object),
    n_samples = uniqueN(state_object@meta.data[[sample_col]])
  )
}))

summary <- rbind(
  data.table(
    context = "All_malignant",
    output_file = all_file,
    n_nuclei = ncol(balanced),
    n_samples = uniqueN(balanced@meta.data[[sample_col]])
  ),
  state_outputs
)
summary[, sampling_design := ifelse(
  context == "All_malignant",
  paste0(CFG$balance$nuclei_per_sample, " per specimen"),
  "subset of globally specimen-balanced All_malignant object"
)]
fwrite(summary, file.path(CFG$paths$tables, "virtual_perturbation_balanced_object_manifest.tsv"), sep = "\t")

reduction <- choose_reduction(balanced)
if (!is.na(reduction)) {
  sample_levels <- expected_ids
  sample_cols <- setNames(grDevices::hcl.colors(length(sample_levels), "Dynamic"), sample_levels)
  p_sample <- DimPlot(
    balanced,
    reduction = reduction,
    group.by = sample_col,
    cols = sample_cols,
    pt.size = 0.45,
    shuffle = TRUE,
    raster = TRUE
  ) + ggtitle(paste0(format(expected_total, big.mark = ","), " balanced malignant nuclei by specimen")) + theme_classic(base_size = 12)
  save_plot_pair(p_sample, file.path(CFG$paths$figures, "virtual_perturbation_10800_balanced_UMAP_by_sample"), 9, 6)

  state_cols <- c(
    Mesoderm_like = "#D73027",
    Progenitor_myoblast = "#FC8D59",
    Myocyte_myotube = "#4575B4",
    Late_myocyte = "#313695"
  )
  p_state <- DimPlot(
    balanced,
    reduction = reduction,
    group.by = state_col,
    cols = state_cols,
    pt.size = 0.45,
    shuffle = TRUE,
    raster = TRUE
  ) + ggtitle("Virtual-perturbation input by developmental state") + theme_classic(base_size = 12)
  save_plot_pair(p_state, file.path(CFG$paths$figures, "virtual_perturbation_10800_balanced_UMAP_by_state"), 8, 6)

  feature_assay <- if ("SCT" %in% Assays(balanced)) "SCT" else "RNA"
  DefaultAssay(balanced) <- feature_assay
  targets <- intersect(CFG$grn$target_genes, rownames(balanced))
  if (length(targets)) {
    p_target <- FeaturePlot(
      balanced,
      features = targets,
      reduction = reduction,
      order = TRUE,
      pt.size = 0.5,
      min.cutoff = "q05",
      max.cutoff = "q98",
      ncol = length(targets)
    ) & theme_classic(base_size = 11)
    save_plot_pair(p_target, file.path(CFG$paths$figures, "virtual_perturbation_10800_balanced_EGFR_ERBB2"), 10, 4.8)
  }
}

write_session_info(file.path(CFG$paths$logs, "Step10_balanced_sampling_sessionInfo.txt"))
cat("Step 10 complete: ", ncol(balanced), " nuclei (", CFG$balance$nuclei_per_sample, " x ", CFG$balance$expected_samples, ").\n", sep = "")
print(summary)


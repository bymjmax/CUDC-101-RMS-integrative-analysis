#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE)
} else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "Matrix", "data.table", "ggplot2"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
})

set.seed(CFG$seed)
options(stringsAsFactors = FALSE, future.globals.maxSize = 80 * 1024^3)
ensure_output_dirs(CFG)

if (!dir.exists(CFG$raw_dir)) stop("Raw-data directory was not found: ", CFG$raw_dir)
sample_metadata <- fread(CFG$metadata$samples)
expected_samples <- sample_metadata$sample_id

sample_dirs <- list.dirs(CFG$raw_dir, recursive = FALSE, full.names = TRUE)
sample_dirs <- sample_dirs[basename(sample_dirs) %in% expected_samples]
names(sample_dirs) <- basename(sample_dirs)

missing_samples <- setdiff(expected_samples, names(sample_dirs))
unexpected_dirs <- setdiff(
  basename(list.dirs(CFG$raw_dir, recursive = FALSE, full.names = TRUE)),
  expected_samples
)
if (length(missing_samples)) {
  stop("Missing expected sample directories: ", paste(missing_samples, collapse = ", "))
}
if (length(unexpected_dirs)) {
  warning("Ignoring directories not listed in sample metadata: ", paste(unexpected_dirs, collapse = ", "))
}
sample_dirs <- sample_dirs[expected_samples]

find_one <- function(files, pattern, label, sample_dir) {
  hit <- files[grepl(pattern, basename(files), ignore.case = TRUE)]
  if (length(hit) != 1L) {
    stop(
      "Expected exactly one ", label, " in ", sample_dir,
      "; found ", length(hit), ": ", paste(basename(hit), collapse = ", ")
    )
  }
  hit
}

read_10x_prefixed <- function(sample_dir) {
  files <- list.files(sample_dir, full.names = TRUE)
  mtx <- find_one(files, "matrix\\.mtx(\\.gz)?$", "matrix file", sample_dir)
  features <- find_one(
    files,
    "(features|genes)\\.tsv(\\.gz)?$",
    "feature/gene file",
    sample_dir
  )
  barcodes <- find_one(files, "barcodes\\.tsv(\\.gz)?$", "barcode file", sample_dir)
  n_feature_columns <- ncol(fread(features, header = FALSE, nrows = 1L))
  feature_column <- if (n_feature_columns >= 2L) 2L else 1L
  ReadMtx(
    mtx = mtx,
    features = features,
    cells = barcodes,
    feature.column = feature_column,
    unique.features = TRUE,
    strip.suffix = FALSE
  )
}

raw_list <- lapply(names(sample_dirs), function(sid) {
  message("Reading ", sid, " from ", sample_dirs[[sid]])
  counts <- read_10x_prefixed(sample_dirs[[sid]])
  object <- CreateSeuratObject(
    counts = counts,
    project = sid,
    min.cells = CFG$qc$min_cells_per_gene,
    min.features = 0
  )
  object$sample_id <- sid
  object$orig.ident <- sid
  object
})
names(raw_list) <- names(sample_dirs)

# Preserve original barcodes when they are already globally unique. If the same
# 10x barcode occurs in more than one specimen, prefix every cell deterministically.
all_cells <- unlist(lapply(raw_list, Cells), use.names = FALSE)
prefix_required <- anyDuplicated(all_cells) > 0L

cell_id_manifest <- rbindlist(lapply(names(raw_list), function(sid) {
  raw_cell <- Cells(raw_list[[sid]])
  if (prefix_required) raw_list[[sid]] <<- RenameCells(raw_list[[sid]], add.cell.id = sid)
  data.table(
    sample_id = sid,
    raw_cell = raw_cell,
    analysis_cell = Cells(raw_list[[sid]]),
    prefix_applied = prefix_required
  )
}))

if (anyDuplicated(unlist(lapply(raw_list, Cells), use.names = FALSE))) {
  stop("Cell identifiers remain duplicated after import.")
}
fwrite(cell_id_manifest, file.path(CFG$paths$tables, "Step01_cell_id_manifest.tsv.gz"), sep = "\t")

for (sid in names(raw_list)) {
  DefaultAssay(raw_list[[sid]]) <- "RNA"
  raw_list[[sid]][["percent.mt"]] <- PercentageFeatureSet(raw_list[[sid]], pattern = "^MT-")
  raw_list[[sid]][["percent.ribo"]] <- PercentageFeatureSet(raw_list[[sid]], pattern = "^RP[SL]")
  raw_list[[sid]][["percent.hb"]] <- PercentageFeatureSet(raw_list[[sid]], pattern = "^HB[AB]")
}

collect_metadata <- function(objects) {
  rbindlist(lapply(names(objects), function(sid) {
    dt <- as.data.table(objects[[sid]]@meta.data, keep.rownames = "cell")
    dt[, sample_id := sid]
    dt
  }), fill = TRUE)
}

summarize_qc <- function(dt) {
  dt[, .(
    cells = .N,
    median_nFeature_RNA = median(nFeature_RNA, na.rm = TRUE),
    median_nCount_RNA = median(nCount_RNA, na.rm = TRUE),
    median_percent_mt = median(percent.mt, na.rm = TRUE),
    max_percent_mt = max(percent.mt, na.rm = TRUE),
    median_percent_ribo = median(percent.ribo, na.rm = TRUE),
    median_percent_hb = median(percent.hb, na.rm = TRUE)
  ), by = sample_id]
}

qc_before <- collect_metadata(raw_list)
fwrite(qc_before, file.path(CFG$paths$qc, "Step01_QC_metadata_before_filtering.tsv.gz"), sep = "\t")
fwrite(summarize_qc(qc_before), file.path(CFG$paths$tables, "Step01_QC_summary_before_filtering.tsv"), sep = "\t")

filtered_list <- list()
filter_summary <- rbindlist(lapply(names(raw_list), function(sid) {
  object <- raw_list[[sid]]
  md <- object@meta.data
  keep <- rownames(md)[
    md$nFeature_RNA >= CFG$qc$min_features &
      md$nFeature_RNA <= CFG$qc$max_features &
      md$percent.mt <= CFG$qc$max_percent_mt
  ]
  filtered_list[[sid]] <<- subset(object, cells = keep)
  data.table(
    sample_id = sid,
    cells_before_filtering = ncol(object),
    cells_after_filtering = length(keep),
    removed_cells = ncol(object) - length(keep),
    retained_fraction = length(keep) / ncol(object)
  )
}))

qc_after <- collect_metadata(filtered_list)
fwrite(filter_summary, file.path(CFG$paths$tables, "Step01_QC_filtering_summary_by_sample.tsv"), sep = "\t")
fwrite(qc_after, file.path(CFG$paths$qc, "Step01_QC_metadata_after_filtering.tsv.gz"), sep = "\t")
fwrite(summarize_qc(qc_after), file.path(CFG$paths$tables, "Step01_QC_summary_after_filtering.tsv"), sep = "\t")

plot_qc <- function(dt, variable, threshold_lines, title, stem) {
  p <- ggplot(dt, aes(x = sample_id, y = .data[[variable]])) +
    geom_violin(scale = "width", linewidth = 0.2) +
    geom_hline(yintercept = threshold_lines, linetype = 2, linewidth = 0.35) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = title, x = "Sample", y = variable)
  save_plot_pair(p, file.path(CFG$paths$figures, stem), 12, 5)
}

plot_qc(
  qc_before, "nFeature_RNA", c(CFG$qc$min_features, CFG$qc$max_features),
  "Before filtering: detected genes per cell", "Step01_before_filtering_nFeature_RNA_by_sample"
)
plot_qc(
  qc_before, "percent.mt", CFG$qc$max_percent_mt,
  "Before filtering: mitochondrial percentage", "Step01_before_filtering_percent_mt_by_sample"
)
plot_qc(
  qc_after, "nFeature_RNA", c(CFG$qc$min_features, CFG$qc$max_features),
  "After filtering: detected genes per cell", "Step01_after_filtering_nFeature_RNA_by_sample"
)
plot_qc(
  qc_after, "percent.mt", CFG$qc$max_percent_mt,
  "After filtering: mitochondrial percentage", "Step01_after_filtering_percent_mt_by_sample"
)

if (CFG$save_intermediates) {
  atomic_save_rds(raw_list, file.path(CFG$paths$objects, "RMS_00_raw_per_sample_list.rds"))
}
atomic_save_rds(filtered_list, file.path(CFG$paths$objects, "RMS_01_per_sample_filtered_list.rds"))
write_session_info(file.path(CFG$paths$logs, "Step01_sessionInfo.txt"))
cat("Step 01 complete: ", sum(filter_summary$cells_after_filtering), " cells retained.\n", sep = "")


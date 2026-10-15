#!/usr/bin/env Rscript

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
repo_root <- if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])), ".."), mustWork = TRUE) else normalizePath(Sys.getenv("RMS_REPO_ROOT", unset = getwd()), mustWork = TRUE)
Sys.setenv(RMS_REPO_ROOT = repo_root)
source(file.path(repo_root, "config", "config.R"))
source(file.path(repo_root, "R", "utils.R"))

require_packages(c("Seurat", "SeuratObject", "data.table", "infercnv"))
suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(infercnv)
})

set.seed(CFG$seed)
ensure_output_dirs(CFG)

input_file <- file.path(CFG$paths$objects, "patient_snRNA_18samples_Step03A_SingleR_annotated.rds")
assert_file(input_file, "SingleR-annotated patient snRNA object")
object <- readRDS(input_file)
object$seurat_clusters <- as.character(object$seurat_clusters)

reference_table <- fread(CFG$metadata$infercnv_references)
assert_columns(reference_table, c("cluster", "lineage_label", "infercnv_group"), "inferCNV reference table")
reference_table[, cluster := as.character(cluster)]
missing_reference <- setdiff(reference_table$cluster, unique(object$seurat_clusters))
if (length(missing_reference)) {
  stop("Configured inferCNV reference clusters are absent: ", paste(missing_reference, collapse = ", "))
}

object$inferCNV_group <- paste0("obs_cluster_", object$seurat_clusters)
for (i in seq_len(nrow(reference_table))) {
  use <- object$seurat_clusters == reference_table$cluster[[i]]
  object$inferCNV_group[use] <- reference_table$infercnv_group[[i]]
}
reference_groups <- reference_table$infercnv_group

group_counts <- as.data.table(table(
  cluster = object$seurat_clusters,
  inferCNV_group = object$inferCNV_group
))
setnames(group_counts, "N", "n_nuclei")
fwrite(group_counts, file.path(CFG$paths$tables, "patient_snRNA_Step04_inferCNV_group_counts.tsv"), sep = "\t")

# Raw RNA counts, never integrated or SCT values, are supplied to inferCNV.
object <- join_assay_layers_if_needed(object, assay = "RNA", layer_pattern = "^counts")
counts <- get_assay_layer(object, assay = "RNA", layer = "counts")
if (ncol(counts) != ncol(object)) stop("RNA count matrix and Seurat object have different cell counts.")
if (!all(colnames(counts) %in% rownames(object@meta.data))) stop("RNA count cells do not match Seurat metadata.")

ordered_groups <- object@meta.data[colnames(counts), "inferCNV_group", drop = TRUE]
if (anyNA(ordered_groups)) stop("inferCNV groups contain NA after count-matrix alignment.")

gene_order_file <- CFG$infercnv$gene_order_file
if (!file.exists(gene_order_file)) {
  if (!CFG$infercnv$allow_reference_download) {
    stop("hg19 gene-order file is absent and automatic download is disabled: ", gene_order_file)
  }
  dir.create(dirname(gene_order_file), recursive = TRUE, showWarnings = FALSE)
  message("Downloading GENCODE v19/hg19 gene-order file to ", gene_order_file)
  utils::download.file(CFG$infercnv$gene_order_url, gene_order_file, mode = "wb")
}
assert_file(gene_order_file, "hg19 gene-order file")
gene_order <- fread(gene_order_file, header = FALSE)
if (ncol(gene_order) != 4L) stop("Gene-order file must contain four columns: symbol, chromosome, start, end.")

common_genes <- intersect(rownames(counts), gene_order[[1L]])
overlap <- data.table(
  n_expression_genes = nrow(counts),
  n_gene_order_genes = nrow(gene_order),
  n_common_genes = length(common_genes),
  overlap_fraction = length(common_genes) / nrow(counts),
  gene_order_md5 = unname(tools::md5sum(gene_order_file))
)
fwrite(overlap, file.path(CFG$paths$tables, "patient_snRNA_Step04_inferCNV_gene_overlap_summary.tsv"), sep = "\t")
if (length(common_genes) < 8000L) warning("Fewer than 8,000 expression genes overlap the hg19 gene-order file.")

annotation_file <- file.path(CFG$paths$infercnv, "patient_snRNA_inferCNV_cell_annotations_reference_10_11_14.txt")
fwrite(
  data.table(cell = colnames(counts), group = ordered_groups),
  annotation_file,
  sep = "\t",
  col.names = FALSE
)

atomic_save_rds(
  object,
  file.path(CFG$paths$objects, "patient_snRNA_18samples_Step04_inferCNV_grouped.rds")
)

infercnv_object <- CreateInfercnvObject(
  raw_counts_matrix = counts,
  annotations_file = annotation_file,
  delim = "\t",
  gene_order_file = gene_order_file,
  ref_group_names = reference_groups
)
if (CFG$save_intermediates) {
  atomic_save_rds(
    infercnv_object,
    file.path(CFG$paths$infercnv, "patient_snRNA_inferCNV_object_created_reference_10_11_14.rds")
  )
}

message("Starting inferCNV. This is the longest preprocessing step.")
infercnv_object <- tryCatch(
  infercnv::run(
    infercnv_object,
    cutoff = CFG$infercnv$cutoff,
    out_dir = CFG$paths$infercnv,
    cluster_by_groups = TRUE,
    denoise = TRUE,
    HMM = TRUE,
    HMM_type = "i6",
    analysis_mode = "subclusters",
    num_threads = CFG$infercnv$threads
  ),
  error = function(e) {
    message(
      "inferCNV stopped with: ", conditionMessage(e), "\n",
      "If checkpoint 15_tumor_subclustersHMMi6.leiden.infercnv_obj exists, ",
      "run scripts/05b_recover_infercnv_stage15.R before Step 06."
    )
    stop(e)
  }
)

atomic_save_rds(
  infercnv_object,
  file.path(CFG$paths$infercnv, "patient_snRNA_inferCNV_object_FINAL_reference_10_11_14.rds")
)
write_session_info(file.path(CFG$paths$logs, "Step05_inferCNV_sessionInfo.txt"))
cat("Step 05 complete: final inferCNV object saved.\n")


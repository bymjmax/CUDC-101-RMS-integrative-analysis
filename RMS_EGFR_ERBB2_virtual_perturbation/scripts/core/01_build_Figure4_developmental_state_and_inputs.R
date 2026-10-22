# ============================================================
# Build Figure 4 developmental-state object and balanced inputs
# Input: Step04D perturbation slim/grouped Seurat object
# Output:
#  1) malignant-only developmental-state object
#  2) balanced Seurat inputs for All malignant and state-specific KO/OE
#  3) expression/state summary tables and preliminary figure files
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})

set.seed(as.integer(Sys.getenv("FIG4_SEED", "1234")))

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
OBJ_DIR <- file.path(OUT_DIR, "02_objects")
INPUT_DIR <- file.path(OUT_DIR, "07_virtual_perturbation/inputs")
PLOT_DIR <- file.path(OUT_DIR, "03_developmental_state_plots")
QC_DIR <- file.path(OUT_DIR, "01_developmental_state_qc")

dir.create(OBJ_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(INPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

MAX_CELLS_PER_SAMPLE_ALL <- as.integer(Sys.getenv("MAX_CELLS_PER_SAMPLE_ALL", "600"))
MAX_CELLS_PER_SAMPLE_STATE <- as.integer(Sys.getenv("MAX_CELLS_PER_SAMPLE_STATE", "300"))
MIN_CONTEXT_CELLS <- as.integer(Sys.getenv("MIN_CONTEXT_CELLS", "1000"))
MIN_CONTEXT_SAMPLES <- as.integer(Sys.getenv("MIN_CONTEXT_SAMPLES", "3"))
N_UMAP_CELLS_PER_SAMPLE_STATE <- as.integer(Sys.getenv("N_UMAP_CELLS_PER_SAMPLE_STATE", "300"))
RUN_UMAP <- as.logical(Sys.getenv("RUN_UMAP_FOR_FIG4B", "TRUE"))

signature_list <- list(
  Mesoderm_like = unique(c(
    "VIM", "FN1", "COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A2",
    "DCN", "LUM", "TAGLN", "PDGFRA", "PDGFRB", "TWIST1", "SNAI1",
    "SNAI2", "ZEB1", "ZEB2", "HAND1", "TBX3", "MEOX1", "MEOX2"
  )),
  Progenitor_myoblast = unique(c(
    "PAX3", "PAX7", "MYF5", "MYOD1", "MET", "FGFR4", "CDH2", "ITGA7",
    "VCAN", "MEF2C", "SIX1", "SIX4", "EYA1", "EYA2", "DLK1"
  )),
  Myocyte_myotube = unique(c(
    "MYOG", "MEF2C", "DES", "ACTA1", "ACTN2", "MYH3", "MYH8", "MYL1",
    "MYL4", "TNNT2", "TNNT3", "TNNI1", "TNNI2", "MYMK", "MYOM1", "TPM2"
  )),
  Late_myocyte = unique(c(
    "MYH1", "MYH2", "MYH7", "MYL2", "MYL3", "CKM", "CASQ1", "ATP2A1",
    "TNNC2", "TNNT3", "TNNI2", "NEB", "TTN", "RYR1", "MYBPC1", "MYBPC2"
  ))
)

mechanism_signature_list <- list(
  EGFR_ERBB_RTK = unique(c(
    "EGFR", "ERBB2", "ERBB3", "ERBB4", "GRB2", "SHC1", "SOS1", "SOS2",
    "PTPN11", "GAB1", "CBL", "AREG", "EREG", "BTC", "NRG1", "NRG2"
  )),
  PI3K_AKT_MTOR = unique(c(
    "PIK3CA", "PIK3CB", "PIK3CD", "PIK3R1", "PIK3R2", "AKT1", "AKT2",
    "AKT3", "MTOR", "RPTOR", "RICTOR", "PDPK1", "PTEN", "TSC1", "TSC2",
    "RHEB", "RPS6KB1", "EIF4EBP1", "FOXO1", "GSK3B", "BAD", "MDM2"
  )),
  MAPK_ERK = unique(c(
    "KRAS", "NRAS", "HRAS", "RAF1", "BRAF", "ARAF", "MAP2K1", "MAP2K2",
    "MAPK1", "MAPK3", "ELK1", "FOS", "JUN", "DUSP4", "DUSP6", "SPRY2",
    "ETV4", "ETV5", "RPS6KA1", "RPS6KA3"
  )),
  Cell_cycle = unique(c(
    "MKI67", "TOP2A", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6",
    "MCM7", "CDK1", "CDK2", "CCNB1", "CCNB2", "CCNA2", "CCND1", "CCNE1",
    "E2F1", "E2F2", "AURKA", "AURKB", "PLK1", "CDC20", "BUB1"
  )),
  Apoptosis = unique(c(
    "CASP3", "CASP7", "CASP8", "CASP9", "BAX", "BAK1", "BCL2", "BCL2L1",
    "BAD", "BID", "APAF1", "TP53", "FAS", "FADD", "TNFRSF10A", "TNFRSF10B", "MCL1"
  )),
  HDAC_chromatin = unique(c(
    "HDAC1", "HDAC2", "HDAC3", "HDAC6", "EP300", "CREBBP", "SMARCA4", "CHD4",
    "MTA1", "MTA2", "RBBP4", "RBBP7", "SIN3A", "NCOR1", "NCOR2", "DNMT1", "EZH2"
  ))
)

get_layer <- function(object, assay_name = "RNA", layer_name = "counts") {
  if (inherits(object[[assay_name]], "Assay5")) {
    return(SeuratObject::LayerData(object, assay = assay_name, layer = layer_name))
  }
  GetAssayData(object, assay = assay_name, slot = layer_name)
}

score_signature <- function(expr_mat, genes) {
  genes_found <- intersect(genes, rownames(expr_mat))
  if (length(genes_found) == 0) {
    return(rep(NA_real_, ncol(expr_mat)))
  }
  as.numeric(Matrix::colMeans(expr_mat[genes_found, , drop = FALSE]))
}

zscore_vec <- function(x) {
  if (all(is.na(x)) || stats::sd(x, na.rm = TRUE) == 0) {
    return(rep(0, length(x)))
  }
  as.numeric(scale(x))
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

sample_cells_by_group <- function(meta, group_cols, max_per_group, seed = 1234) {
  set.seed(seed)
  dt <- as.data.table(meta, keep.rownames = "cell")
  dt <- dt[complete.cases(dt[, ..group_cols])]
  selected <- dt[, {
    n_take <- min(.N, max_per_group)
    .(cell = sample(cell, n_take))
  }, by = group_cols]$cell
  selected
}

cat("Reading input object:\n", INPUT_RDS, "\n")
obj <- readRDS(INPUT_RDS)
if (!inherits(obj, "Seurat")) stop("Input is not a Seurat object.")
if (!"malignancy_status" %in% colnames(obj@meta.data)) stop("malignancy_status column missing.")

DefaultAssay(obj) <- "RNA"
if (!all(c("EGFR", "ERBB2") %in% rownames(obj))) {
  stop("EGFR and/or ERBB2 missing from RNA assay.")
}

cat("Subsetting malignant nuclei...\n")
mal <- subset(obj, subset = malignancy_status == "Malignant")
rm(obj); gc()

cat("Malignant nuclei:", ncol(mal), "\n")

cat("Normalizing malignant object...\n")
mal <- NormalizeData(mal, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
DefaultAssay(mal) <- "RNA"
expr <- get_layer(mal, "RNA", "data")
counts <- get_layer(mal, "RNA", "counts")

# Developmental signature scoring
cat("Scoring developmental signatures...\n")
score_mat <- sapply(signature_list, function(gs) score_signature(expr, gs))
score_z <- apply(score_mat, 2, zscore_vec)
rownames(score_z) <- colnames(mal)

for (nm in colnames(score_mat)) {
  mal[[paste0("score_raw_", nm)]] <- score_mat[, nm]
  mal[[paste0("score_z_", nm)]] <- score_z[, nm]
}

state_map <- c(
  Mesoderm_like = "Mesoderm-like",
  Progenitor_myoblast = "Progenitor-myoblast",
  Myocyte_myotube = "Myocyte-myotube",
  Late_myocyte = "Late-myocyte"
)

max_idx <- max.col(score_z, ties.method = "first")
assigned_key <- colnames(score_z)[max_idx]
mal$developmental_state_final <- unname(state_map[assigned_key])

sorted_scores <- t(apply(score_z, 1, sort, decreasing = TRUE))
mal$developmental_state_margin <- sorted_scores[, 1] - sorted_scores[, 2]
mal$developmental_state_assignment_method <- "signature_max_zscore_from_Step04D_malignant"

cat("Developmental-state counts:\n")
print(table(mal$developmental_state_final, useNA = "ifany"))

state_counts <- as.data.table(table(mal$developmental_state_final, useNA = "ifany"))
setnames(state_counts, c("developmental_state_final", "n_nuclei"))
fwrite(state_counts, file.path(QC_DIR, "developmental_state_counts.tsv"), sep = "\t")

# Signature gene coverage
coverage_dt <- rbindlist(lapply(names(signature_list), function(nm) {
  data.table(
    signature = nm,
    n_genes_defined = length(signature_list[[nm]]),
    n_genes_present = length(intersect(signature_list[[nm]], rownames(mal))),
    genes_present = paste(intersect(signature_list[[nm]], rownames(mal)), collapse = ";"),
    genes_missing = paste(setdiff(signature_list[[nm]], rownames(mal)), collapse = ";")
  )
}), fill = TRUE)
fwrite(coverage_dt, file.path(QC_DIR, "developmental_signature_gene_coverage.tsv"), sep = "\t")

# Mechanism signature scoring on native malignant cells
cat("Scoring mechanism signatures in native malignant nuclei...\n")
mech_score_mat <- sapply(mechanism_signature_list, function(gs) score_signature(expr, gs))
mech_score_z <- apply(mech_score_mat, 2, zscore_vec)
rownames(mech_score_z) <- colnames(mal)
for (nm in colnames(mech_score_mat)) {
  mal[[paste0("native_score_raw_", nm)]] <- mech_score_mat[, nm]
  mal[[paste0("native_score_z_", nm)]] <- mech_score_z[, nm]
}

# Target expression and co-detection
for (gene in c("EGFR", "ERBB2")) {
  mal[[paste0(gene, "_detected")]] <- as.numeric(counts[gene, ] > 0)
  mal[[paste0(gene, "_lognorm")]] <- as.numeric(expr[gene, ])
}
mal$EGFR_ERBB2_double_detected <- ifelse(mal$EGFR_detected > 0 & mal$ERBB2_detected > 0, "Double-detected", "Other")
mal$EGFR_or_ERBB2_detected <- ifelse(mal$EGFR_detected > 0 | mal$ERBB2_detected > 0, "Any-detected", "Neither-detected")

sample_col <- intersect(c("original_id", "sample_id", "orig.ident"), colnames(mal@meta.data))[1]
if (is.na(sample_col)) stop("No sample column found.")
cat("Sample column:", sample_col, "\n")

# Target expression summary by developmental state
expr_summary <- rbindlist(lapply(c("EGFR", "ERBB2"), function(gene) {
  rbindlist(lapply(split(seq_len(ncol(mal)), mal$developmental_state_final), function(idx) {
    state <- unique(mal$developmental_state_final[idx])[1]
    data.table(
      gene = gene,
      developmental_state_final = state,
      n_nuclei = length(idx),
      pct_detected = mean(counts[gene, idx] > 0) * 100,
      avg_lognorm = mean(expr[gene, idx]),
      median_lognorm = stats::median(expr[gene, idx])
    )
  }))
}))
fwrite(expr_summary, file.path(QC_DIR, "EGFR_ERBB2_expression_by_developmental_state.tsv"), sep = "\t")

sample_state_counts <- as.data.table(table(
  sample = mal@meta.data[[sample_col]],
  developmental_state_final = mal$developmental_state_final
))
setnames(sample_state_counts, c("sample", "developmental_state_final", "n_nuclei"))
fwrite(sample_state_counts, file.path(QC_DIR, "sample_by_developmental_state_counts.tsv"), sep = "\t")

# Save developmental-state object
step06_file <- file.path(OBJ_DIR, "patient_snRNA_malignant_only_Step06_developmental_state_signature.rds")
saveRDS(mal, step06_file)
cat("Saved Step06-like developmental-state object:\n", step06_file, "\n")

# Balanced inputs for KO/OE
cat("Building balanced All malignant input...\n")
all_cells <- sample_cells_by_group(
  meta = mal@meta.data,
  group_cols = sample_col,
  max_per_group = MAX_CELLS_PER_SAMPLE_ALL,
  seed = 1234
)
all_obj <- subset(mal, cells = all_cells)
all_file <- file.path(INPUT_DIR, "All_malignant_balanced_Seurat_object.rds")
saveRDS(all_obj, all_file)
cat("Saved:", all_file, " cells=", ncol(all_obj), "\n")

input_summary <- data.table(
  context = "All_malignant",
  file = all_file,
  n_cells = ncol(all_obj),
  n_samples = length(unique(all_obj@meta.data[[sample_col]])),
  max_cells_per_sample = MAX_CELLS_PER_SAMPLE_ALL
)

# Backward-compatible copy for old Step07G script name
legacy_dir <- file.path(OUT_DIR, "07_virtual_KO/EGFR_KO_All_malignant")
dir.create(legacy_dir, recursive = TRUE, showWarnings = FALSE)
legacy_file <- file.path(legacy_dir, "EGFR_KO_All_malignant_balanced_Seurat_object.rds")
saveRDS(all_obj, legacy_file)

state_levels <- c("Mesoderm-like", "Progenitor-myoblast", "Myocyte-myotube", "Late-myocyte")
for (st in state_levels) {
  st_meta <- mal@meta.data[mal$developmental_state_final == st, , drop = FALSE]
  n_st <- nrow(st_meta)
  n_samp <- length(unique(st_meta[[sample_col]]))
  context_name <- safe_name(st)
  if (n_st < MIN_CONTEXT_CELLS || n_samp < MIN_CONTEXT_SAMPLES) {
    warning("Skipping ", st, ": insufficient cells/samples (cells=", n_st, ", samples=", n_samp, ").")
    input_summary <- rbind(input_summary, data.table(
      context = context_name,
      file = NA_character_,
      n_cells = n_st,
      n_samples = n_samp,
      max_cells_per_sample = MAX_CELLS_PER_SAMPLE_STATE
    ), fill = TRUE)
    next
  }
  st_cells <- sample_cells_by_group(
    meta = st_meta,
    group_cols = sample_col,
    max_per_group = MAX_CELLS_PER_SAMPLE_STATE,
    seed = 1234
  )
  st_obj <- subset(mal, cells = st_cells)
  st_file <- file.path(INPUT_DIR, paste0(context_name, "_balanced_Seurat_object.rds"))
  saveRDS(st_obj, st_file)
  cat("Saved:", st_file, " cells=", ncol(st_obj), "\n")
  input_summary <- rbind(input_summary, data.table(
    context = context_name,
    file = st_file,
    n_cells = ncol(st_obj),
    n_samples = length(unique(st_obj@meta.data[[sample_col]])),
    max_cells_per_sample = MAX_CELLS_PER_SAMPLE_STATE
  ), fill = TRUE)
  rm(st_obj); gc()
}

fwrite(input_summary, file.path(INPUT_DIR, "balanced_input_summary.tsv"), sep = "\t")
print(input_summary)

# Native target/pathway summary plots
plot_dt <- copy(expr_summary)
plot_dt[, developmental_state_final := factor(developmental_state_final, levels = state_levels)]
p_dot <- ggplot(plot_dt, aes(x = developmental_state_final, y = gene)) +
  geom_point(aes(size = pct_detected, color = avg_lognorm)) +
  scale_size_continuous(range = c(1.5, 8)) +
  labs(x = NULL, y = NULL, size = "% detected", color = "Avg log-normalized expression",
       title = "EGFR/ERBB2 expression across malignant developmental states") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), plot.title = element_text(hjust = 0.5, face = "bold"))
ggsave(file.path(PLOT_DIR, "Fig4B_EGFR_ERBB2_dotplot_by_developmental_state.pdf"), p_dot, width = 7.2, height = 3.8)
ggsave(file.path(PLOT_DIR, "Fig4B_EGFR_ERBB2_dotplot_by_developmental_state.png"), p_dot, width = 7.2, height = 3.8, dpi = 600)

# Optional UMAP for visualization only
if (RUN_UMAP) {
  cat("Creating downsampled UMAP object for visualization...\n")
  umap_cells <- sample_cells_by_group(
    meta = mal@meta.data,
    group_cols = c(sample_col, "developmental_state_final"),
    max_per_group = N_UMAP_CELLS_PER_SAMPLE_STATE,
    seed = 1234
  )
  plot_obj <- subset(mal, cells = umap_cells)
  plot_obj <- NormalizeData(plot_obj, assay = "RNA", verbose = FALSE)
  plot_obj <- FindVariableFeatures(plot_obj, assay = "RNA", selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  plot_obj <- ScaleData(plot_obj, assay = "RNA", features = VariableFeatures(plot_obj), verbose = FALSE)
  plot_obj <- RunPCA(plot_obj, assay = "RNA", features = VariableFeatures(plot_obj), npcs = 30, verbose = FALSE)
  plot_obj <- RunUMAP(plot_obj, dims = 1:30, reduction = "pca", verbose = FALSE)
  saveRDS(plot_obj, file.path(OBJ_DIR, "Fig4_developmental_state_downsampled_UMAP_object.rds"))
  
  p_state <- DimPlot(plot_obj, reduction = "umap", group.by = "developmental_state_final", pt.size = 0.25) +
    ggtitle("RMS malignant nuclei developmental states") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(file.path(PLOT_DIR, "Fig4B_downsampled_UMAP_by_developmental_state.pdf"), p_state, width = 7, height = 5.5)
  ggsave(file.path(PLOT_DIR, "Fig4B_downsampled_UMAP_by_developmental_state.png"), p_state, width = 7, height = 5.5, dpi = 600)
  
  p_egfr <- FeaturePlot(plot_obj, features = "EGFR", reduction = "umap", pt.size = 0.25) + ggtitle("EGFR")
  p_erbb2 <- FeaturePlot(plot_obj, features = "ERBB2", reduction = "umap", pt.size = 0.25) + ggtitle("ERBB2")
  ggsave(file.path(PLOT_DIR, "Fig4B_downsampled_UMAP_EGFR.pdf"), p_egfr, width = 6, height = 5)
  ggsave(file.path(PLOT_DIR, "Fig4B_downsampled_UMAP_ERBB2.pdf"), p_erbb2, width = 6, height = 5)
  ggsave(file.path(PLOT_DIR, "Fig4B_downsampled_UMAP_EGFR.png"), p_egfr, width = 6, height = 5, dpi = 600)
  ggsave(file.path(PLOT_DIR, "Fig4B_downsampled_UMAP_ERBB2.png"), p_erbb2, width = 6, height = 5, dpi = 600)
  rm(plot_obj); gc()
}

capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo_01_build_developmental_state.txt"))
cat("\nDONE. Outputs saved to:\n", OUT_DIR, "\n")

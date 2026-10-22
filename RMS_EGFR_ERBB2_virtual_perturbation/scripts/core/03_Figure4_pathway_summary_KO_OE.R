# ============================================================
# Figure 4 pathway-level summary for KO/OE perturbation outputs
# Note: scTenifoldNet/scTenifoldKnk Z-scores reflect regulatory
# perturbation magnitude, not expression up/down direction.
# This script therefore reports pathway perturbation enrichment/burden.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260703 data")
OUT_DIR <- Sys.getenv("FIG4_OUT_DIR", file.path(PROJECT_DIR, "scTenifoldKnk/result/Figure4_developmental_KO_OE"))
PERT_DIR <- file.path(OUT_DIR, "07_virtual_perturbation")
PATHWAY_DIR <- file.path(OUT_DIR, "08_pathway_summary")
dir.create(PATHWAY_DIR, recursive = TRUE, showWarnings = FALSE)

pathway_sets <- list(
  EGFR_ERBB_RTK = unique(c("EGFR", "ERBB2", "ERBB3", "ERBB4", "GRB2", "SHC1", "SOS1", "SOS2", "PTPN11", "GAB1", "CBL", "AREG", "EREG", "BTC", "NRG1", "NRG2")),
  PI3K_AKT_MTOR = unique(c("PIK3CA", "PIK3CB", "PIK3CD", "PIK3R1", "PIK3R2", "AKT1", "AKT2", "AKT3", "MTOR", "RPTOR", "RICTOR", "PDPK1", "PTEN", "TSC1", "TSC2", "RHEB", "RPS6KB1", "EIF4EBP1", "FOXO1", "GSK3B", "BAD", "MDM2")),
  MAPK_ERK = unique(c("KRAS", "NRAS", "HRAS", "RAF1", "BRAF", "ARAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3", "ELK1", "FOS", "JUN", "DUSP4", "DUSP6", "SPRY2", "ETV4", "ETV5", "RPS6KA1", "RPS6KA3")),
  Cell_cycle_E2F_G2M = unique(c("MKI67", "TOP2A", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "CDK1", "CDK2", "CCNB1", "CCNB2", "CCNA2", "CCND1", "CCNE1", "E2F1", "E2F2", "AURKA", "AURKB", "PLK1", "CDC20", "BUB1")),
  Apoptosis_P53 = unique(c("CASP3", "CASP7", "CASP8", "CASP9", "BAX", "BAK1", "BCL2", "BCL2L1", "BAD", "BID", "APAF1", "TP53", "FAS", "FADD", "TNFRSF10A", "TNFRSF10B", "MCL1", "CDKN1A", "BBC3", "PMAIP1")),
  Myogenesis = unique(c("PAX3", "PAX7", "MYF5", "MYOD1", "MYOG", "MEF2C", "DES", "ACTA1", "ACTN2", "MYH3", "MYH8", "MYH1", "MYH2", "MYH7", "MYL1", "MYL2", "MYL3", "TNNT3", "TNNI2", "CKM", "MYMK", "TTN", "RYR1")),
  Mesoderm_like_EMT = unique(c("VIM", "FN1", "COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A2", "DCN", "LUM", "TAGLN", "PDGFRA", "PDGFRB", "TWIST1", "SNAI1", "SNAI2", "ZEB1", "ZEB2", "HAND1", "TBX3", "MEOX1")),
  HDAC_chromatin = unique(c("HDAC1", "HDAC2", "HDAC3", "HDAC6", "EP300", "CREBBP", "SMARCA4", "CHD4", "MTA1", "MTA2", "RBBP4", "RBBP7", "SIN3A", "NCOR1", "NCOR2", "DNMT1", "EZH2"))
)

files <- list.files(PERT_DIR, pattern = "_differential_regulation_complete\\.tsv$", recursive = TRUE, full.names = TRUE)
if (length(files) == 0) stop("No differential regulation TSV files found under: ", PERT_DIR)
cat("Found files:", length(files), "\n")

parse_file_info <- function(f) {
  parts <- strsplit(normalizePath(f, mustWork = FALSE), .Platform$file.sep, fixed = TRUE)[[1]]
  # Expected: .../07_virtual_perturbation/{context}/{KO|OE}/{run_name}/{file}
  idx <- which(parts == "07_virtual_perturbation")
  context <- if (length(idx) > 0 && length(parts) >= idx + 1) parts[idx + 1] else NA_character_
  mode <- if (length(idx) > 0 && length(parts) >= idx + 2) parts[idx + 2] else NA_character_
  run <- if (length(idx) > 0 && length(parts) >= idx + 3) parts[idx + 3] else basename(dirname(f))
  data.table(file = f, context = context, mode = mode, perturbation = run)
}

file_info <- rbindlist(lapply(files, parse_file_info), fill = TRUE)
fwrite(file_info, file.path(PATHWAY_DIR, "differential_regulation_files.tsv"), sep = "\t")

analyze_one <- function(f, context, mode, perturbation) {
  dt <- fread(f)
  if (!all(c("gene", "Z", "p.adj", "significant_strict") %in% colnames(dt))) {
    stop("Required columns missing in: ", f)
  }
  dt <- dt[is.finite(Z)]
  dt[, gene := as.character(gene)]
  bg_genes <- unique(dt$gene)
  sig_genes <- unique(dt[significant_strict == TRUE, gene])
  n_bg <- length(bg_genes)
  n_sig <- length(sig_genes)
  
  res <- rbindlist(lapply(names(pathway_sets), function(pw) {
    genes <- intersect(pathway_sets[[pw]], bg_genes)
    if (length(genes) < 3) {
      return(data.table(context = context, mode = mode, perturbation = perturbation, pathway = pw,
                        n_pathway_genes = length(genes), mean_Z = NA_real_, median_Z = NA_real_,
                        wilcox_p = NA_real_, n_sig_in_pathway = NA_integer_, fisher_p = NA_real_, odds_ratio = NA_real_))
    }
    in_pw <- dt$gene %in% genes
    wilcox_p <- tryCatch(stats::wilcox.test(dt$Z[in_pw], dt$Z[!in_pw], alternative = "greater")$p.value, error = function(e) NA_real_)
    a <- sum(sig_genes %in% genes)
    b <- length(genes) - a
    c <- n_sig - a
    d <- n_bg - length(genes) - c
    fisher_res <- tryCatch(stats::fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater"), error = function(e) NULL)
    data.table(
      context = context,
      mode = mode,
      perturbation = perturbation,
      pathway = pw,
      n_pathway_genes = length(genes),
      mean_Z = mean(dt$Z[in_pw], na.rm = TRUE),
      median_Z = stats::median(dt$Z[in_pw], na.rm = TRUE),
      wilcox_p = wilcox_p,
      n_sig_in_pathway = a,
      n_sig_total = n_sig,
      fisher_p = if (is.null(fisher_res)) NA_real_ else fisher_res$p.value,
      odds_ratio = if (is.null(fisher_res)) NA_real_ else unname(fisher_res$estimate)
    )
  }), fill = TRUE)
  res[, wilcox_FDR := p.adjust(wilcox_p, method = "fdr"), by = .(context, mode, perturbation)]
  res[, fisher_FDR := p.adjust(fisher_p, method = "fdr"), by = .(context, mode, perturbation)]
  res
}

all_pathway <- rbindlist(lapply(seq_len(nrow(file_info)), function(i) {
  analyze_one(file_info$file[i], file_info$context[i], file_info$mode[i], file_info$perturbation[i])
}), fill = TRUE)

fwrite(all_pathway, file.path(PATHWAY_DIR, "Figure4_KO_OE_pathway_perturbation_summary.tsv"), sep = "\t")

plot_dt <- copy(all_pathway)
plot_dt[, pathway := factor(pathway, levels = rev(names(pathway_sets)))]
plot_dt[, perturbation_label := paste(context, mode, perturbation, sep = " | ")]
plot_dt[, neglog10_wilcox_FDR := -log10(pmax(wilcox_FDR, 1e-300))]

# Main heatmap: pathway perturbation magnitude enrichment
p <- ggplot(plot_dt, aes(x = perturbation_label, y = pathway)) +
  geom_tile(aes(fill = mean_Z), color = "white", linewidth = 0.2) +
  geom_point(aes(size = neglog10_wilcox_FDR), shape = 21, fill = "white", alpha = 0.85) +
  labs(
    title = "Figure 4 pathway perturbation burden after EGFR/ERBB2 KO/OE",
    subtitle = "Mean Z indicates regulatory perturbation magnitude, not expression direction",
    x = NULL,
    y = NULL,
    fill = "Mean Z",
    size = "-log10 FDR"
  ) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1), plot.title = element_text(hjust = 0.5, face = "bold"), plot.subtitle = element_text(hjust = 0.5))

ggsave(file.path(PATHWAY_DIR, "Figure4_KO_OE_pathway_perturbation_heatmap.pdf"), p, width = max(9, 0.35 * length(unique(plot_dt$perturbation_label))), height = 5.5)
ggsave(file.path(PATHWAY_DIR, "Figure4_KO_OE_pathway_perturbation_heatmap.png"), p, width = max(9, 0.35 * length(unique(plot_dt$perturbation_label))), height = 5.5, dpi = 600)

capture.output(sessionInfo(), file = file.path(PATHWAY_DIR, "sessionInfo.txt"))
cat("\nDONE. Pathway outputs saved to:\n", PATHWAY_DIR, "\n")

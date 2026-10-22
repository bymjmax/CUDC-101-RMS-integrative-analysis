#!/usr/bin/env Rscript
# =============================================================================
# Figure 4 / Figure S5 size-matched plotting script
# Matched to:
#   17_Figure4_All_malignant_article_style_FINAL_ranked_enrichment
#
# Purpose:
#   1. Keep Figure 4 panels consistent with the ranked-enrichment version.
#   2. Rebuild Figure S5 using the same panel widths, point-size mappings,
#      volcano settings, enrichment dot sizes, fonts, and legends as Figure 4.
#   3. Use top-ranked enrichment terms by adjusted P value, without
#      mechanism-prioritized term selection.
#
# Main outputs:
#   23_Figure4_S5_matched_to_17_raw_volcano_axes_v2/
#     main_figure/
#     supplementary_figure/
#     combined/
#     tables/
#
# Academic notes:
#   - Enrichment terms are ranked by BH-adjusted P value.
#   - Z scores indicate GRN-level perturbation magnitude, not expression
#     activation/inhibition direction.
#   - This version keeps all v19 contents and styles, but expands volcano
#     axes to display raw perturbation Z and FDR-derived values. Stored
#     FDR = 0 values are displayed at -log10(FDR)=300 because the exact
#     finite value cannot be recovered after numerical underflow.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Package 'patchwork' is required. Please install it in infercnv_env.")
}
if (!requireNamespace("ggrepel", quietly = TRUE)) {
  stop("Package 'ggrepel' is required. Please install it in infercnv_env.")
}
if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  stop("Package 'clusterProfiler' is required for enrichment plots.")
}
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  stop("Package 'org.Hs.eg.db' is required for enrichment plots.")
}

suppressPackageStartupMessages({
  library(patchwork)
  library(ggrepel)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

options(stringsAsFactors = FALSE)
options(bitmapType = "cairo")

# =============================================================================
# 0. Paths
# =============================================================================

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260703 data")
BASE_DIR    <- Sys.getenv("FIG4_OUT_DIR", file.path(PROJECT_DIR, "scTenifoldKnk/result/Figure4_developmental_KO_OE"))
VIRT_DIR    <- file.path(BASE_DIR, "07_virtual_perturbation/All_malignant")
PATHWAY_DIR <- file.path(BASE_DIR, "08_pathway_summary")

# The reference version whose Figure 4 style is being matched.
REF17_DIR <- file.path(BASE_DIR, "17_Figure4_All_malignant_article_style_FINAL_ranked_enrichment")

OUT_DIR <- file.path(BASE_DIR, "23_Figure4_S5_matched_to_17_raw_volcano_axes_v2")
MAIN_DIR <- file.path(OUT_DIR, "main_figure")
SUPP_DIR <- file.path(OUT_DIR, "supplementary_figure")
COMB_DIR <- file.path(OUT_DIR, "combined")
TAB_DIR  <- file.path(OUT_DIR, "tables")

for (d in c(OUT_DIR, MAIN_DIR, SUPP_DIR, COMB_DIR, TAB_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("PROJECT_DIR:", PROJECT_DIR, "\n")
cat("BASE_DIR:", BASE_DIR, "\n")
cat("VIRT_DIR:", VIRT_DIR, "\n")
cat("PATHWAY_DIR:", PATHWAY_DIR, "\n")
cat("REF17_DIR:", REF17_DIR, "\n")
cat("OUT_DIR:", OUT_DIR, "\n")

# =============================================================================
# 1. Figure 4 reference-matched graphical settings
# =============================================================================

# These settings are used for both Figure 4 and Figure S5 so the panel and
# point sizes correspond directly.

BASE_SIZE         <- 10.5
TITLE_SIZE        <- 13
SUBTITLE_SIZE     <- 8.7
AXIS_TITLE_SIZE   <- 10.5
AXIS_TEXT_SIZE    <- 8.5
STRIP_TEXT_SIZE   <- 8.5
LEGEND_TITLE_SIZE <- 9.5
LEGEND_TEXT_SIZE  <- 8.5

# For volcano plots, use full-height raw FDR-derived display.
# FDR = 0 in exported tables represents numerical underflow; its exact
# finite -log10(FDR) cannot be recovered, so it is displayed at 300.
VOLCANO_Y_CAP <- as.numeric(Sys.getenv("FIG4_VOLCANO_Y_CAP", "300"))
if (is.na(VOLCANO_Y_CAP) || VOLCANO_Y_CAP <= 0) VOLCANO_Y_CAP <- 300
VOLCANO_Y_TOP_PAD <- as.numeric(Sys.getenv("FIG4_VOLCANO_Y_TOP_PAD", "20"))
if (is.na(VOLCANO_Y_TOP_PAD) || VOLCANO_Y_TOP_PAD < 0) VOLCANO_Y_TOP_PAD <- 20
VOLCANO_X_PAD_FRAC <- as.numeric(Sys.getenv("FIG4_VOLCANO_X_PAD_FRAC", "0.10"))
if (is.na(VOLCANO_X_PAD_FRAC) || VOLCANO_X_PAD_FRAC < 0) VOLCANO_X_PAD_FRAC <- 0.10

VOLCANO_POINT_SIZE_NONSIG <- 1.10
VOLCANO_POINT_SIZE_SIG    <- 1.35
VOLCANO_LABEL_SIZE        <- 2.65
VOLCANO_LINE_WIDTH        <- 0.30

ENRICH_DOT_RANGE <- c(2.0, 5.2)     # Same as Figure 4 ranked-enrichment style.
BUBBLE_DOT_RANGE <- c(0.8, 7.0)     # Same as Figure 4E ranked-enrichment style.

SIGNIFICANT_FDR_CUTOFF <- 0.05
SIGNIFICANT_ABSZ_CUTOFF <- 1

PAIR_WIDTHS <- c(1.04, 1.00)        # volcano : enrichment, matched across Fig4/S5.

COL_NOTSIG <- "grey70"
COL_SIG    <- "#E64B35"
COL_KO     <- "#4C78A8"
COL_OE     <- "#E15759"

# Strict academic default: do not filter disease-category KEGG terms.
# If TRUE, disease-category KEGG terms are removed from visualization only,
# while full enrichment tables remain unfiltered.
FILTER_BROAD_DISEASE_KEGG <- Sys.getenv("FIG4_FILTER_DISEASE_KEGG", "FALSE") %in%
  c("TRUE", "True", "true", "1", "yes", "YES")

DISEASE_KEGG_REGEX <- paste(c(
  "cancer", "carcinoma", "infection", "viral", "bacterial",
  "addiction", "diabetic", "diabetes", "alzheimer", "parkinson",
  "huntington", "hepatitis", "tuberculosis", "malaria", "influenza",
  "covid", "endocrine resistance", "platinum drug resistance"
), collapse = "|")

# =============================================================================
# 2. Helpers
# =============================================================================

save_plot <- function(p, prefix, outdir, width, height, dpi = 450) {
  png_file <- file.path(outdir, paste0(prefix, ".png"))
  pdf_file <- file.path(outdir, paste0(prefix, ".pdf"))
  ggplot2::ggsave(png_file, p, width = width, height = height, dpi = dpi,
                  bg = "white", limitsize = FALSE)
  ggplot2::ggsave(pdf_file, p, width = width, height = height,
                  bg = "white", limitsize = FALSE)
  cat("Saved:", png_file, "\n")
}

theme_fig4 <- function(base_size = BASE_SIZE) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(color = "grey92", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey65", linewidth = 0.3),
      strip.text = element_text(size = STRIP_TEXT_SIZE, face = "bold"),
      plot.title = element_text(size = TITLE_SIZE, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = SUBTITLE_SIZE, color = "grey35", hjust = 0),
      axis.title = element_text(size = AXIS_TITLE_SIZE, color = "black"),
      axis.text = element_text(size = AXIS_TEXT_SIZE, color = "grey20"),
      legend.title = element_text(size = LEGEND_TITLE_SIZE, face = "bold"),
      legend.text = element_text(size = LEGEND_TEXT_SIZE),
      plot.margin = margin(5, 7, 5, 7)
    )
}

neglog10 <- function(x) {
  x <- as.numeric(x)
  x[is.na(x)] <- 1
  -log10(pmax(x, 1e-300))
}

wrap_text <- function(x, width = 38) {
  vapply(as.character(x), function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

parse_gene_ratio <- function(x) {
  x <- as.character(x)
  out <- sapply(strsplit(x, "/", fixed = TRUE), function(v) {
    if (length(v) == 2) as.numeric(v[1]) / as.numeric(v[2]) else NA_real_
  })
  as.numeric(out)
}

volcano_xlim <- function(dt, min_left = -2.5, min_right = 5.5, pad_frac = VOLCANO_X_PAD_FRAC) {
  z <- as.numeric(dt$Z)
  z <- z[is.finite(z)]
  if (length(z) == 0) return(c(min_left, min_right))
  lo <- min(z, na.rm = TRUE)
  hi <- max(z, na.rm = TRUE)
  span <- max(hi - lo, 1)
  c(min(min_left, lo - span * pad_frac), max(min_right, hi + span * pad_frac))
}

pick_col <- function(nms, patterns, label, required = TRUE) {
  for (p in patterns) {
    hit <- grep(p, nms, ignore.case = TRUE, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  if (required) {
    stop("Cannot find ", label, " column. Available columns:\n", paste(nms, collapse = ", "))
  }
  NA_character_
}

pretty_perturbation <- function(x) {
  x <- as.character(x)
  out <- x
  out[grepl("EGFR_ERBB2_double_KO", x, ignore.case = TRUE)] <- "EGFR+ERBB2 KO"
  out[grepl("EGFR_ERBB2_double_OE", x, ignore.case = TRUE)] <- "EGFR+ERBB2 OE"
  out[grepl("EGFR_single_KO", x, ignore.case = TRUE)] <- "EGFR KO"
  out[grepl("ERBB2_single_KO", x, ignore.case = TRUE)] <- "ERBB2 KO"
  out[grepl("EGFR_single_OE", x, ignore.case = TRUE)] <- "EGFR OE"
  out[grepl("ERBB2_single_OE", x, ignore.case = TRUE)] <- "ERBB2 OE"
  out
}

sig_star <- function(fdr) {
  fdr <- as.numeric(fdr)
  ifelse(is.na(fdr), "",
         ifelse(fdr < 0.001, "***",
                ifelse(fdr < 0.01, "**",
                       ifelse(fdr < 0.05, "*", ""))))
}

# =============================================================================
# 3. Input files
# =============================================================================

dr_files <- c(
  EGFR_single_KO = file.path(VIRT_DIR, "KO", "EGFR_single_KO", "EGFR_single_KO_differential_regulation_complete.tsv"),
  ERBB2_single_KO = file.path(VIRT_DIR, "KO", "ERBB2_single_KO", "ERBB2_single_KO_differential_regulation_complete.tsv"),
  EGFR_ERBB2_double_KO = file.path(VIRT_DIR, "KO", "EGFR_ERBB2_double_KO", "EGFR_ERBB2_double_KO_differential_regulation_complete.tsv"),
  EGFR_single_OE = file.path(VIRT_DIR, "OE", "EGFR_single_OE", "EGFR_single_OE_differential_regulation_complete.tsv"),
  ERBB2_single_OE = file.path(VIRT_DIR, "OE", "ERBB2_single_OE", "ERBB2_single_OE_differential_regulation_complete.tsv"),
  EGFR_ERBB2_double_OE = file.path(VIRT_DIR, "OE", "EGFR_ERBB2_double_OE", "EGFR_ERBB2_double_OE_differential_regulation_complete.tsv")
)

pathway_summary_file <- file.path(PATHWAY_DIR, "Figure4_KO_OE_pathway_perturbation_summary.tsv")

missing_files <- c(dr_files, pathway_summary_file)[!file.exists(c(dr_files, pathway_summary_file))]
if (length(missing_files) > 0) {
  stop("Missing required files:\n", paste(missing_files, collapse = "\n"))
}

# =============================================================================
# 4. Read gene-wise perturbation tables
# =============================================================================

read_dr <- function(file, pert) {
  dt <- data.table::fread(file)
  nms <- names(dt)

  gene_col <- pick_col(nms, c("^gene$", "gene_symbol", "^symbol$"), "gene")
  z_col <- pick_col(nms, c("^Z$", "^z$", "z_score", "Z_score", "score"), "Z")
  fdr_col <- pick_col(
    nms,
    c("^FDR$", "^fdr$", "p\\.adj", "p\\.adjust", "padj", "adj.*p", "qvalue"),
    "FDR / adjusted P value"
  )

  out <- data.table(
    gene = as.character(dt[[gene_col]]),
    Z = as.numeric(dt[[z_col]]),
    FDR = as.numeric(dt[[fdr_col]]),
    perturbation = pert
  )
  out <- out[!is.na(gene) & !is.na(Z) & !is.na(FDR)]
  out[, absZ := abs(Z)]
  out[, neglog10FDR_raw := neglog10(FDR)]
  out[, neglog10FDR_plot := pmin(neglog10FDR_raw, VOLCANO_Y_CAP)]
  out[, significant := FDR < SIGNIFICANT_FDR_CUTOFF & absZ >= SIGNIFICANT_ABSZ_CUTOFF]
  out[, perturb_label := pretty_perturbation(perturbation)]
  out[, perturb_label := factor(
    perturb_label,
    levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE")
  )]
  out[]
}

message("Reading gene-wise perturbation tables...")
dr_list <- lapply(names(dr_files), function(nm) read_dr(dr_files[[nm]], nm))
names(dr_list) <- names(dr_files)
all_dr <- data.table::rbindlist(dr_list, fill = TRUE)
data.table::fwrite(all_dr, file.path(TAB_DIR, "all_gene_wise_perturbation_tables_merged.tsv"), sep = "\t")

# =============================================================================
# 5. Read pathway summary
# =============================================================================

message("Reading pathway summary...")
path_dt <- data.table::fread(pathway_summary_file)
if (!"context" %in% names(path_dt)) path_dt[, context := "All_malignant"]
path_all <- path_dt[context == "All_malignant"]
if (nrow(path_all) == 0) path_all <- path_dt

# Robust column names from previous scripts.
if (!"pathway" %in% names(path_all)) {
  stop("Pathway summary must contain a 'pathway' column.")
}
if (!"perturbation" %in% names(path_all)) {
  stop("Pathway summary must contain a 'perturbation' column.")
}
if (!"mean_Z" %in% names(path_all)) {
  z_col <- pick_col(names(path_all), c("mean.*Z", "mean.*z", "avg.*Z", "avg.*z", "^Z$", "^z$"), "mean_Z")
  data.table::setnames(path_all, z_col, "mean_Z")
}
if (!"n_pathway_genes" %in% names(path_all)) {
  path_all[, n_pathway_genes := 3L]
}
if (!"wilcox_FDR" %in% names(path_all)) path_all[, wilcox_FDR := NA_real_]
if (!"fisher_FDR" %in% names(path_all)) path_all[, fisher_FDR := NA_real_]

path_all[, perturb_label := pretty_perturbation(perturbation)]
path_all[, perturb_label := factor(
  perturb_label,
  levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE")
)]
path_all[, mean_Z := as.numeric(mean_Z)]
path_all[, mean_Z_abs := abs(mean_Z)]
path_all[, combined_sig := pmin(
  fifelse(is.na(wilcox_FDR), 1, wilcox_FDR),
  fifelse(is.na(fisher_FDR), 1, fisher_FDR)
)]
data.table::fwrite(path_all, file.path(TAB_DIR, "pathway_summary_all_malignant.tsv"), sep = "\t")

# =============================================================================
# 6. Enrichment
# =============================================================================

run_enrichment <- function(genes, universe_genes) {
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  universe_genes <- unique(as.character(universe_genes))
  universe_genes <- universe_genes[!is.na(universe_genes) & universe_genes != ""]

  if (length(genes) < 5) {
    return(list(ok = FALSE, reason = "Too few significant genes for enrichment.", dt = data.table()))
  }

  suppressMessages({
    eg <- tryCatch(
      clusterProfiler::bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
      error = function(e) NULL
    )
    universe_map <- tryCatch(
      clusterProfiler::bitr(universe_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
      error = function(e) NULL
    )
  })

  if (is.null(eg) || nrow(eg) < 5) {
    return(list(ok = FALSE, reason = "Too few SYMBOL-to-ENTREZ mappings.", dt = data.table()))
  }

  universe_entrez <- NULL
  if (!is.null(universe_map) && nrow(universe_map) > 0) {
    universe_entrez <- unique(universe_map$ENTREZID)
  }

  enrich_list <- list()

  ego <- tryCatch(
    clusterProfiler::enrichGO(
      gene = unique(eg$ENTREZID),
      universe = universe_entrez,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.2,
      qvalueCutoff = 0.2,
      readable = TRUE
    ),
    error = function(e) NULL
  )
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    tmp <- data.table::as.data.table(as.data.frame(ego))
    tmp[, source := "GO_BP"]
    enrich_list[[length(enrich_list) + 1]] <- tmp
  }

  ekegg <- tryCatch(
    clusterProfiler::enrichKEGG(
      gene = unique(eg$ENTREZID),
      universe = universe_entrez,
      organism = "hsa",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.2,
      qvalueCutoff = 0.2
    ),
    error = function(e) NULL
  )
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    tmp <- data.table::as.data.table(as.data.frame(ekegg))
    tmp[, source := "KEGG"]
    enrich_list[[length(enrich_list) + 1]] <- tmp
  }

  if (length(enrich_list) == 0) {
    return(list(ok = FALSE, reason = "No enriched terms passed thresholds.", dt = data.table()))
  }

  res <- data.table::rbindlist(enrich_list, fill = TRUE)
  res[, GeneRatio_num := parse_gene_ratio(GeneRatio)]
  res[, neglog10_padj := neglog10(p.adjust)]
  res[, broad_disease_kegg := source == "KEGG" & grepl(DISEASE_KEGG_REGEX, Description, ignore.case = TRUE)]
  data.table::setorder(res, source, p.adjust, -Count, -GeneRatio_num)

  list(ok = TRUE, reason = "OK", dt = res)
}

message("Running enrichment...")
universe_all <- unique(all_dr$gene)
enrich_list <- list()
for (nm in names(dr_list)) {
  sig_genes <- dr_list[[nm]][significant == TRUE, gene]
  enr <- run_enrichment(sig_genes, universe_all)
  enrich_list[[nm]] <- enr
  if (nrow(enr$dt) > 0) {
    outname <- paste0(nm, "_ranked_enrichment_full.tsv")
    data.table::fwrite(enr$dt, file.path(TAB_DIR, outname), sep = "\t")
  }
}

# =============================================================================
# 7. Plot functions, exactly shared by Figure 4 and S5
# =============================================================================

make_volcano <- function(dt, title, subtitle = NULL, xlim = NULL, label_top_n = 8) {
  plot_dt <- copy(dt)
  top_labels <- unique(c(
    "EGFR", "ERBB2",
    plot_dt[significant == TRUE][order(FDR, -absZ)][1:min(label_top_n, .N), gene]
  ))
  plot_dt[, label := ifelse(gene %in% top_labels & significant == TRUE, gene, "")]

  p <- ggplot(plot_dt, aes(x = Z, y = neglog10FDR_plot)) +
    geom_point(data = plot_dt[significant == FALSE],
               color = COL_NOTSIG, size = VOLCANO_POINT_SIZE_NONSIG, alpha = 0.78) +
    geom_point(data = plot_dt[significant == TRUE],
               color = COL_SIG, size = VOLCANO_POINT_SIZE_SIG, alpha = 0.95) +
    geom_hline(yintercept = -log10(SIGNIFICANT_FDR_CUTOFF),
               linetype = "dashed", color = "#D95F02", linewidth = VOLCANO_LINE_WIDTH) +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey55", linewidth = VOLCANO_LINE_WIDTH) +
    ggrepel::geom_text_repel(
      aes(label = label),
      size = VOLCANO_LABEL_SIZE,
      max.overlaps = Inf,
      min.segment.length = 0.05,
      box.padding = 0.25,
      point.padding = 0.1,
      segment.color = "grey25",
      segment.size = 0.25,
      show.legend = FALSE
    ) +
    scale_y_continuous(limits = c(0, VOLCANO_Y_CAP + VOLCANO_Y_TOP_PAD),
                       breaks = pretty(c(0, VOLCANO_Y_CAP), n = 4),
                       expand = expansion(mult = c(0.01, 0.04))) +
    labs(
      title = title,
      subtitle = subtitle,
      x = "Perturbation Z score",
      y = expression(-log[10]("FDR"))
    ) +
    theme_fig4() +
    theme(
      legend.position = "top",
      plot.title = element_text(size = 12.5, face = "bold"),
      plot.subtitle = element_text(size = 8.5, color = "grey35")
    )

  if (!is.null(xlim)) p <- p + coord_cartesian(xlim = xlim, clip = "off")

  p
}

make_enrichment_dot <- function(enr, title, top_n_per_source = 5) {
  if (!isTRUE(enr$ok) || nrow(enr$dt) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.62, label = title, size = 4.4, fontface = "bold") +
        annotate("text", x = 0.5, y = 0.44, label = enr$reason, size = 3.3, color = "grey35") +
        coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
        theme_void()
    )
  }

  dt <- copy(enr$dt)

  # Strict default: rank by adjusted P value. Optional disease KEGG filtering is
  # visualization-only and does not affect exported full tables.
  if (isTRUE(FILTER_BROAD_DISEASE_KEGG)) {
    dt_plot <- dt[broad_disease_kegg != TRUE]
    if (nrow(dt_plot) >= min(3, top_n_per_source)) dt <- dt_plot
  }

  data.table::setorder(dt, source, p.adjust, -Count, -GeneRatio_num)
  dt <- dt[, head(.SD, top_n_per_source), by = source]
  dt[, Description_wrapped := wrap_text(Description, width = 38)]
  dt[, term := factor(Description_wrapped, levels = rev(unique(Description_wrapped)))]

  ggplot(dt, aes(x = GeneRatio_num, y = term)) +
    geom_point(aes(size = Count, color = neglog10_padj), alpha = 0.95) +
    facet_wrap(~ source, scales = "free_y", ncol = 1) +
    scale_color_gradient(low = "#2C7FB8", high = "#D7301F", name = expression(-log[10]("adj.P"))) +
    scale_size_continuous(range = ENRICH_DOT_RANGE, name = "Count") +
    labs(
      title = title,
      subtitle = "Top-ranked terms by adjusted P value",
      x = "Gene ratio",
      y = NULL
    ) +
    theme_fig4(base_size = 9.5) +
    theme(
      plot.title = element_text(face = "bold", size = 12.5),
      plot.subtitle = element_text(size = 8.5, color = "grey35"),
      axis.text.y = element_text(size = 7.8, lineheight = 0.9),
      legend.position = "right",
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.2)
    )
}

pair_panel <- function(left, right) {
  (left | right) + patchwork::plot_layout(widths = PAIR_WIDTHS)
}

make_workflow <- function() {
  workflow_df <- data.frame(
    x = c(1, 3, 5, 7, 9, 11),
    y = c(1, 1, 1, 1, 1, 1),
    fill = c("#E8F1FA", "#E8F5E9", "#FFF3E0", "#FCE4EC", "#EDE7F6", "#FFF8E1"),
    label = c(
      "All RMS\nmalignant nuclei",
      "Shared WT GRN\nconstruction",
      "EGFR / ERBB2\nvirtual KO",
      "EGFR / ERBB2\nvirtual OE",
      "Gene-wise regulatory\nperturbation",
      "Pathway-level\nsummarization"
    )
  )
  arrow_df <- data.frame(
    x = c(1.65, 3.65, 5.65, 7.65, 9.65),
    xend = c(2.35, 4.35, 6.35, 8.35, 10.35),
    y = 1, yend = 1
  )

  ggplot() +
    geom_segment(data = arrow_df, aes(x = x, xend = xend, y = y, yend = yend),
                 arrow = arrow(length = unit(0.18, "cm")),
                 linewidth = 0.5, color = "grey20") +
    geom_label(data = workflow_df, aes(x = x, y = y, label = label, fill = fill),
               linewidth = 0.25, color = "black", size = 3.6) +
    scale_fill_identity() +
    annotate("text", x = 6, y = 0.55,
             label = "Interpretation focuses on GRN-level perturbation magnitude rather than direct expression direction.",
             size = 3.2, color = "grey35") +
    coord_cartesian(xlim = c(0.2, 11.8), ylim = c(0.35, 1.35), clip = "off") +
    theme_void(base_size = 11) +
    ggtitle("Fig. 4A  All-malignant EGFR/ERBB2 virtual perturbation workflow") +
    theme(plot.title = element_text(face = "bold", hjust = 0, size = 13))
}

make_pathway_bar <- function(path_all) {
  selected_pathways_main <- c("EGFR_ERBB_RTK", "MAPK_ERK", "Cell_cycle_E2F_G2M", "Myogenesis", "Mesoderm_like_EMT")

  dt <- copy(path_all[
    pathway %in% selected_pathways_main &
      perturbation %in% c("EGFR_ERBB2_double_KO", "EGFR_ERBB2_double_OE") &
      n_pathway_genes >= 3 &
      !is.na(mean_Z)
  ])

  if (nrow(dt) == 0) {
    stop("No selected pathway rows found for Figure 4D.")
  }

  dt[, pathway := factor(pathway, levels = rev(selected_pathways_main))]
  dt[, direction_group := ifelse(perturbation == "EGFR_ERBB2_double_KO", "Double KO", "Double OE")]
  dt[, plot_value := ifelse(direction_group == "Double KO", -mean_Z_abs, mean_Z_abs)]
  dt[, star := sig_star(combined_sig)]

  ggplot(dt, aes(x = plot_value, y = pathway, fill = direction_group)) +
    geom_col(width = 0.72, color = "grey25", linewidth = 0.25) +
    geom_vline(xintercept = 0, color = "grey40", linewidth = 0.4) +
    geom_text(aes(label = star, x = plot_value + ifelse(plot_value >= 0, 0.18, -0.18)),
              size = 3.2, color = "black") +
    scale_fill_manual(values = c("Double KO" = COL_KO, "Double OE" = COL_OE)) +
    labs(
      title = "Fig. 4D  Selected pathway-level perturbation after EGFR/ERBB2 double perturbation",
      subtitle = "KO is shown to the left and OE to the right; bar length indicates |mean Z|. Asterisks denote pathway significance.",
      x = "Pathway perturbation magnitude",
      y = NULL,
      fill = NULL
    ) +
    theme_fig4(base_size = 10.8) +
    theme(legend.position = "top")
}

make_gene_bubble <- function(all_dr, title, subtitle, max_genes = 12, full = FALSE) {
  rank_dt <- all_dr[significant == TRUE, .(
    n_models = uniqueN(perturbation),
    best_FDR = min(FDR, na.rm = TRUE),
    max_absZ = max(absZ, na.rm = TRUE)
  ), by = gene][order(-n_models, best_FDR, -max_absZ)]

  priority <- c("EGFR", "ERBB2", "COL1A1", "COL1A2", "COL3A1", "FOS", "FOSB", "NR4A1", "DLC1", "BICC1", "EMP1", "ERRFI1")

  if (isTRUE(full)) {
    gene_keep <- unique(c(priority[priority %in% rank_dt$gene], rank_dt$gene))
    gene_keep <- gene_keep[1:min(20, length(gene_keep))]
  } else {
    gene_keep <- unique(c(priority[priority %in% rank_dt$gene], rank_dt$gene))
    gene_keep <- gene_keep[1:min(max_genes, length(gene_keep))]
  }

  dt <- copy(all_dr[gene %in% gene_keep])
  dt[, gene := factor(gene, levels = rev(gene_keep))]
  dt[, neglog10FDR_size := pmin(neglog10FDR_raw, 100)]
  dt[, absZ_color := pmin(absZ, 10)]
  dt[, perturb_label := factor(
    as.character(perturb_label),
    levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE")
  )]

  ggplot(dt, aes(x = perturb_label, y = gene)) +
    geom_point(aes(size = neglog10FDR_size, color = absZ_color, alpha = significant)) +
    scale_color_gradient(low = "#16324F", high = "#5DA5DA", limits = c(0, 10),
                         name = "Perturbation |Z|\n(capped at 10)") +
    scale_size_continuous(range = BUBBLE_DOT_RANGE, limits = c(0, 100),
                          name = "-log10(FDR)\n(capped at 100)") +
    scale_alpha_manual(values = c("FALSE" = 0.18, "TRUE" = 0.95), guide = "none") +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_fig4(base_size = 10.5) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1),
          legend.position = "right")
}

make_full_pathway_heatmap <- function(path_all) {
  keep_pathways <- c("EGFR_ERBB_RTK", "PI3K_AKT_MTOR", "MAPK_ERK", "Cell_cycle_E2F_G2M",
                     "Apoptosis_P53", "Myogenesis", "Mesoderm_like_EMT", "HDAC_chromatin")
  keep_models <- c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE")

  dt <- copy(path_all)
  dt[, perturb_label := pretty_perturbation(perturbation)]
  dt <- dt[pathway %in% keep_pathways & perturb_label %in% keep_models]
  dt[, pathway := factor(pathway, levels = rev(keep_pathways))]
  dt[, perturb_label := factor(perturb_label, levels = keep_models)]
  dt[, star := sig_star(combined_sig)]
  dt[, show_value := ifelse(n_pathway_genes >= 3, mean_Z, NA_real_)]

  ggplot(dt, aes(x = perturb_label, y = pathway)) +
    geom_tile(aes(fill = show_value), color = "white", linewidth = 0.35) +
    geom_tile(data = dt[n_pathway_genes < 3], fill = "grey70", color = "white", linewidth = 0.35) +
    geom_text(aes(label = star), size = 2.8) +
    scale_fill_gradient2(low = "#D8C6BC", mid = "#F4F4F4", high = "#5E4FA2",
                         midpoint = 0, na.value = "grey70", name = "Mean perturbation Z") +
    labs(
      title = "Figure S5C  Full pathway perturbation heatmap across all all-malignant EGFR/ERBB2 KO/OE models",
      subtitle = "Grey tiles indicate insufficient pathway-gene overlap (n < 3).",
      x = NULL,
      y = NULL
    ) +
    theme_fig4(base_size = 10.5) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1),
          panel.grid = element_blank())
}

make_mechanism <- function() {
  box_df <- data.frame(
    x = c(1.0, 3.0, 5.2, 5.2, 7.8),
    y = c(1.45, 1.45, 2.12, 0.78, 1.45),
    fill = c("#E8F1FA", "#FFF3E0", "#EDE7F6", "#E8F5E9", "#FCE4EC"),
    label = c(
      "All RMS\nmalignant nuclei",
      "EGFR/ERBB2\nvirtual KO/OE",
      "RTK and MAPK/ERK\nregulatory remodeling",
      "Myogenic and\nmesenchymal-like programs",
      "CUDC-101 validation\np-AKT / p-ERK reduction\ngrowth inhibition\napoptosis induction"
    )
  )
  arr_df <- data.frame(
    x = c(1.72, 3.68, 3.68, 6.0, 6.0),
    y = c(1.45, 1.52, 1.38, 2.02, 0.88),
    xend = c(2.35, 4.6, 4.6, 7.0, 7.0),
    yend = c(1.45, 2.0, 0.95, 1.55, 1.35)
  )

  ggplot() +
    geom_segment(data = arr_df, aes(x = x, y = y, xend = xend, yend = yend),
                 arrow = arrow(length = unit(0.18, "cm")),
                 linewidth = 0.55, color = "grey20") +
    geom_label(data = box_df, aes(x = x, y = y, label = label, fill = fill),
               linewidth = 0.25, size = 3.35) +
    scale_fill_identity() +
    annotate("text", x = 4.55, y = 2.82,
             label = "Computational perturbation supports regulatory vulnerability;\nsignaling direction is experimentally supported by Figure 5.",
             size = 2.9, color = "grey35") +
    coord_cartesian(xlim = c(0.2, 8.7), ylim = c(0.1, 3.02), clip = "off") +
    theme_void(base_size = 11) +
    ggtitle("Fig. 4F  Model linking all-malignant EGFR/ERBB2 perturbation to CUDC-101 response") +
    theme(plot.title = element_text(face = "bold", hjust = 0, size = 13))
}

# =============================================================================
# 8. Build Figure 4 panels, matched to ranked-enrichment style
# =============================================================================

message("Building Figure 4 panels...")

p4A <- make_workflow()

subtitle_volcano <- paste0(
  "Each point represents one gene. Significant perturbed genes: FDR < 0.05 and |Z| >= 1. ",
  "FDR=0 is displayed at -log10(FDR)=", VOLCANO_Y_CAP, " due to numerical underflow."
)

p4B_vol <- make_volcano(
  dr_list[["EGFR_ERBB2_double_KO"]],
  title = "Gene-wise perturbation",
  subtitle = subtitle_volcano,
  xlim = volcano_xlim(dr_list[["EGFR_ERBB2_double_KO"]], min_left = -2.5, min_right = 5.5)
)
p4B_enr <- make_enrichment_dot(
  enrich_list[["EGFR_ERBB2_double_KO"]],
  title = "Top-ranked GO/KEGG enrichment",
  top_n_per_source = 5
)
p4B <- pair_panel(p4B_vol, p4B_enr) +
  patchwork::plot_annotation(
    title = "Fig. 4B  EGFR/ERBB2 double-KO perturbation",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0))
  )

p4C_vol <- make_volcano(
  dr_list[["EGFR_ERBB2_double_OE"]],
  title = "Gene-wise perturbation",
  subtitle = subtitle_volcano,
  xlim = volcano_xlim(dr_list[["EGFR_ERBB2_double_OE"]], min_left = -1.0, min_right = 10.0)
)
p4C_enr <- make_enrichment_dot(
  enrich_list[["EGFR_ERBB2_double_OE"]],
  title = "Top-ranked GO/KEGG enrichment",
  top_n_per_source = 5
)
p4C <- pair_panel(p4C_vol, p4C_enr) +
  patchwork::plot_annotation(
    title = "Fig. 4C  EGFR/ERBB2 double-OE perturbation",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0))
  )

p4D <- make_pathway_bar(path_all)
p4E <- make_gene_bubble(
  all_dr,
  title = "Fig. 4E  Representative perturbed genes in all malignant nuclei",
  subtitle = "Targets and recurrently perturbed genes are shown across single and double KO/OE models.",
  max_genes = 12,
  full = FALSE
)
p4F <- make_mechanism()

main_combined <- p4A / p4B / p4C / p4D / p4E / p4F +
  patchwork::plot_layout(heights = c(0.55, 1.32, 1.32, 0.92, 1.05, 0.90))

save_plot(p4A, "Figure4A_workflow", MAIN_DIR, width = 11.2, height = 2.7)
save_plot(p4B, "Figure4B_double_KO_volcano_enrichment", MAIN_DIR, width = 11.8, height = 5.2)
save_plot(p4C, "Figure4C_double_OE_volcano_enrichment", MAIN_DIR, width = 11.8, height = 5.2)
save_plot(p4D, "Figure4D_selected_pathway_barplot", MAIN_DIR, width = 10.2, height = 4.6)
save_plot(p4E, "Figure4E_representative_gene_bubbleplot", MAIN_DIR, width = 8.6, height = 5.1)
save_plot(p4F, "Figure4F_mechanism_scheme", MAIN_DIR, width = 10.3, height = 4.3)
save_plot(main_combined, "Figure4_main_combined_matched_to_17_raw_volcano_axes", COMB_DIR, width = 12.5, height = 23)

# =============================================================================
# 9. Build S5 using the exact same functions and dot-size mappings as Figure 4
# =============================================================================

message("Building Figure S5 panels matched to Figure 4...")

make_single_pair <- function(model_key, title_prefix, top_n_per_source = 5, xlim = NULL) {
  vol <- make_volcano(
    dr_list[[model_key]],
    title = paste0(title_prefix, " gene-wise perturbation"),
    subtitle = subtitle_volcano,
    xlim = xlim
  )
  enr <- make_enrichment_dot(
    enrich_list[[model_key]],
    title = paste0(title_prefix, " top-ranked enrichment"),
    top_n_per_source = top_n_per_source
  )
  pair_panel(vol, enr)
}

# S5A: single KO. The height/width per row matches Figure 4B/Figure 4C panel geometry.
pS5A_EGFR <- make_single_pair(
  "EGFR_single_KO",
  "EGFR KO",
  top_n_per_source = 5,
  xlim = volcano_xlim(dr_list[["EGFR_single_KO"]], min_left = -2.5, min_right = 5.5)
)
pS5A_ERBB2 <- make_single_pair(
  "ERBB2_single_KO",
  "ERBB2 KO",
  top_n_per_source = 5,
  xlim = volcano_xlim(dr_list[["ERBB2_single_KO"]], min_left = -2.5, min_right = 5.5)
)
pS5A <- (pS5A_EGFR / pS5A_ERBB2) +
  patchwork::plot_layout(heights = c(1, 1)) +
  patchwork::plot_annotation(
    title = "Figure S5A  Complete single-KO gene-wise perturbation and top-ranked enrichment",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0))
  )

# S5B: single OE. Same panel geometry and dot-size mapping as S5A and Figure 4B/C.
pS5B_EGFR <- make_single_pair(
  "EGFR_single_OE",
  "EGFR OE",
  top_n_per_source = 5,
  xlim = volcano_xlim(dr_list[["EGFR_single_OE"]], min_left = -1.0, min_right = 10.0)
)
pS5B_ERBB2 <- make_single_pair(
  "ERBB2_single_OE",
  "ERBB2 OE",
  top_n_per_source = 5,
  xlim = volcano_xlim(dr_list[["ERBB2_single_OE"]], min_left = -1.0, min_right = 10.0)
)
pS5B <- (pS5B_EGFR / pS5B_ERBB2) +
  patchwork::plot_layout(heights = c(1, 1)) +
  patchwork::plot_annotation(
    title = "Figure S5B  Complete single-OE gene-wise perturbation and top-ranked enrichment",
    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0))
  )

pS5C <- make_full_pathway_heatmap(path_all)
pS5D <- make_gene_bubble(
  all_dr,
  title = "Figure S5D  Recurrently significant perturbed genes across all all-malignant EGFR/ERBB2 KO/OE models",
  subtitle = "The full significant-gene table is exported as TSV.",
  max_genes = 20,
  full = TRUE
)

data.table::fwrite(all_dr[significant == TRUE], file.path(TAB_DIR, "FigureS5D_all_significant_perturbed_genes.tsv"), sep = "\t")

save_plot(pS5A, "FigureS5A_single_KO_gene_perturbation_enrichment", SUPP_DIR, width = 11.8, height = 10.3)
save_plot(pS5B, "FigureS5B_single_OE_gene_perturbation_enrichment", SUPP_DIR, width = 11.8, height = 10.3)
save_plot(pS5C, "FigureS5C_full_pathway_heatmap", SUPP_DIR, width = 10.5, height = 6.8)
save_plot(pS5D, "FigureS5D_all_significant_gene_plot", SUPP_DIR, width = 9.4, height = 6.2)

# Wrap nested patchwork objects as single panels to avoid internal panel recounting.
supp_combined <- patchwork::wrap_elements(panel = pS5A) /
  patchwork::wrap_elements(panel = pS5B) /
  patchwork::wrap_elements(panel = pS5C) /
  patchwork::wrap_elements(panel = pS5D) +
  patchwork::plot_layout(heights = c(1.35, 1.35, 0.9, 0.9))

save_plot(supp_combined, "FigureS5_combined_matched_to_Figure4_in_17_raw_volcano_axes", COMB_DIR,
          width = 12.5, height = 28)

# =============================================================================
# 10. Manifest and notes
# =============================================================================

note <- c(
  "Figure S5 matching note:",
  "1. S5A/S5B volcano plots use the same function and point sizes as Figure 4B/C.",
  "2. Volcano plots display raw perturbation Z values and FDR-derived -log10(FDR) values; stored FDR=0 is displayed at 300 due to numerical underflow.",
  "3. S5A/S5B enrichment dotplots use the same dot-size range, font sizes, and volcano:enrichment width ratio as Figure 4B/C.",
  "3. S5D bubble plot uses the same dot-size and color mappings as Figure 4E.",
  "4. Enrichment terms are ranked by adjusted P value without mechanism-prioritized term selection.",
  paste0("5. Broad disease-category KEGG filtering for visualization: ", FILTER_BROAD_DISEASE_KEGG, "."),
  paste0("6. Reference style directory: ", REF17_DIR)
)
writeLines(note, file.path(OUT_DIR, "FigureS5_matching_to_Figure4_in_17_note.txt"))

manifest <- data.table(file = list.files(OUT_DIR, recursive = TRUE, full.names = TRUE))
manifest[, size_bytes := file.info(file)$size]
data.table::fwrite(manifest, file.path(OUT_DIR, "Figure4_S5_matched_to_17_manifest.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo_Figure4_S5_matched_to_17.txt"))

message("\nDONE. Figure 4 / Figure S5 matched outputs saved to:")
message("  Main figure: ", MAIN_DIR)
message("  Supplementary figure: ", SUPP_DIR)
message("  Combined: ", COMB_DIR)
message("  Tables: ", TAB_DIR)
message("  Manifest: ", file.path(OUT_DIR, "Figure4_S5_matched_to_17_manifest.tsv"))

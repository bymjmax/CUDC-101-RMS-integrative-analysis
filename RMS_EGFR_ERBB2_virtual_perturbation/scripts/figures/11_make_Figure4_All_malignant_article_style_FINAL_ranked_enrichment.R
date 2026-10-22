#!/usr/bin/env Rscript
# =============================================================================
# Figure 4 All_malignant-only article-style FINAL ranked-enrichment plotting script
# -----------------------------------------------------------------------------
# Optimizations in this version:
#   1. Volcano plots use capped -log10(FDR) to improve readability.
#   2. Main Fig. 4D keeps only interpretable selected pathways and removes
#      empty/insufficient-overlap pathway rows from the main figure.
#   3. Main combined layout places Fig. 4E and Fig. 4F vertically, avoiding legend
#      and title overlap.
#   4. Enrichment dotplots keep top 5-6 interpretable terms with wrapped labels
#      and optional filtering of broad disease-name KEGG terms.
#   5. If clusterProfiler is unavailable, the script falls back to a custom
#      pathway bubble panel rather than leaving a blank placeholder.
#
# Main figure:
#   A: colorful workflow
#   B: double KO volcano + enrichment / pathway bubble
#   C: double OE volcano + enrichment / pathway bubble
#   D: selected pathway bar plot
#   E: representative genes bubble plot
#   F: mechanism scheme
#
# Supplementary figure:
#   S5A: single KO complete gene-wise perturbation + enrichment / pathway bubble
#   S5B: single OE complete gene-wise perturbation + enrichment / pathway bubble
#   S5C: full pathway heatmap
#   S5D: all significant perturbed genes table / plot
#
# Notes:
#   - This script uses only All_malignant virtual perturbation results.
#   - Z score is interpreted as GRN-level perturbation magnitude, not expression
#     direction.
#   - CUDC-101 signaling direction should be supported by wet experiments
#     such as p-AKT/p-ERK, proliferation, and apoptosis assays.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
})

has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)

if (has_pkg("patchwork")) library(patchwork)
if (has_pkg("ggrepel")) library(ggrepel)

# Optional enrichment packages
HAS_CLUSTERPROFILER <- has_pkg("clusterProfiler")
HAS_ORGDB <- has_pkg("org.Hs.eg.db")
HAS_ENRICHPLOT <- has_pkg("enrichplot")

if (HAS_CLUSTERPROFILER) suppressPackageStartupMessages(library(clusterProfiler))
if (HAS_ORGDB) suppressPackageStartupMessages(library(org.Hs.eg.db))
if (HAS_ENRICHPLOT) suppressPackageStartupMessages(library(enrichplot))

# =============================================================================
# User paths
# =============================================================================

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260703 data")
BASE_DIR <- Sys.getenv("FIG4_OUT_DIR", file.path(PROJECT_DIR, "scTenifoldKnk/result/Figure4_developmental_KO_OE"))
VIRT_DIR <- file.path(BASE_DIR, "07_virtual_perturbation", "All_malignant")
PATHWAY_DIR <- file.path(BASE_DIR, "08_pathway_summary")

OUT_DIR <- file.path(BASE_DIR, "17_Figure4_All_malignant_article_style_FINAL_ranked_enrichment")
MAIN_DIR <- file.path(OUT_DIR, "main_figure")
SUPP_DIR <- file.path(OUT_DIR, "supplementary_figure")
TABLE_DIR <- file.path(OUT_DIR, "tables")
COMBINED_DIR <- file.path(OUT_DIR, "combined")

for (d in c(OUT_DIR, MAIN_DIR, SUPP_DIR, TABLE_DIR, COMBINED_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

message("PROJECT_DIR: ", PROJECT_DIR)
message("BASE_DIR: ", BASE_DIR)
message("VIRT_DIR: ", VIRT_DIR)
message("PATHWAY_DIR: ", PATHWAY_DIR)
message("OUT_DIR: ", OUT_DIR)
message("clusterProfiler available: ", HAS_CLUSTERPROFILER)
message("org.Hs.eg.db available: ", HAS_ORGDB)

# =============================================================================
# Parameters
# =============================================================================

VOLCANO_Y_CAP <- as.numeric(Sys.getenv("FIG4_VOLCANO_Y_CAP", "100"))
if (is.na(VOLCANO_Y_CAP) || VOLCANO_Y_CAP <= 0) VOLCANO_Y_CAP <- 100

ENRICH_TOP_N_PER_SOURCE <- as.integer(Sys.getenv("FIG4_ENRICH_TOP_N", "5"))
if (is.na(ENRICH_TOP_N_PER_SOURCE) || ENRICH_TOP_N_PER_SOURCE <= 0) ENRICH_TOP_N_PER_SOURCE <- 5

SIGNIFICANT_FDR_CUTOFF <- as.numeric(Sys.getenv("FIG4_SIG_FDR", "0.05"))
SIGNIFICANT_ABSZ_CUTOFF <- as.numeric(Sys.getenv("FIG4_SIG_ABSZ", "1"))

# Strict visualization default:
#   FALSE = show the statistically top-ranked terms by adjusted P value without
#           mechanism-based prioritization or disease-term filtering.
#   TRUE  = remove broad disease-category KEGG terms from the plot only.
#           Full enrichment tables are still exported unfiltered.
FILTER_BROAD_DISEASE_KEGG <- Sys.getenv("FIG4_FILTER_DISEASE_KEGG", "FALSE") %in% c("TRUE", "True", "true", "1", "yes", "YES")

DISEASE_KEGG_REGEX <- paste(c(
  "cancer", "carcinoma", "infection", "viral", "bacterial",
  "addiction", "diabetic", "diabetes", "alzheimer", "parkinson",
  "huntington", "hepatitis", "tuberculosis", "malaria", "influenza",
  "covid", "endocrine resistance", "platinum drug resistance"
), collapse = "|")

# =============================================================================
# Input files
# =============================================================================

summary_file <- file.path(VIRT_DIR, "Figure4_All_malignant_KO_OE_summary.tsv")
pathway_summary_file <- file.path(PATHWAY_DIR, "Figure4_KO_OE_pathway_perturbation_summary.tsv")

dr_files <- c(
  EGFR_single_KO = file.path(VIRT_DIR, "KO", "EGFR_single_KO", "EGFR_single_KO_differential_regulation_complete.tsv"),
  ERBB2_single_KO = file.path(VIRT_DIR, "KO", "ERBB2_single_KO", "ERBB2_single_KO_differential_regulation_complete.tsv"),
  EGFR_ERBB2_double_KO = file.path(VIRT_DIR, "KO", "EGFR_ERBB2_double_KO", "EGFR_ERBB2_double_KO_differential_regulation_complete.tsv"),
  EGFR_single_OE = file.path(VIRT_DIR, "OE", "EGFR_single_OE", "EGFR_single_OE_differential_regulation_complete.tsv"),
  ERBB2_single_OE = file.path(VIRT_DIR, "OE", "ERBB2_single_OE", "ERBB2_single_OE_differential_regulation_complete.tsv"),
  EGFR_ERBB2_double_OE = file.path(VIRT_DIR, "OE", "EGFR_ERBB2_double_OE", "EGFR_ERBB2_double_OE_differential_regulation_complete.tsv")
)

required_files <- c(summary_file, pathway_summary_file, dr_files)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required files:\n", paste(missing_files, collapse = "\n"))
}

# =============================================================================
# Helpers
# =============================================================================

save_plot <- function(p, filename, outdir, width = 7, height = 5, dpi = 450) {
  png_file <- file.path(outdir, paste0(filename, ".png"))
  pdf_file <- file.path(outdir, paste0(filename, ".pdf"))
  ggsave(png_file, p, width = width, height = height, dpi = dpi, bg = "white", limitsize = FALSE)
  ggsave(pdf_file, p, width = width, height = height, bg = "white", limitsize = FALSE)
  message("Saved: ", png_file)
}

standard_theme <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0, size = base_size + 2),
      plot.subtitle = element_text(size = base_size - 1, color = "grey30"),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey60"),
      strip.text = element_text(face = "bold"),
      axis.text = element_text(color = "grey20"),
      legend.title = element_text(face = "bold"),
      legend.text = element_text(color = "grey20")
    )
}

neglog10 <- function(x) {
  x <- as.numeric(x)
  x[is.na(x)] <- 1
  -log10(pmax(x, 1e-300))
}

wrap_text <- function(x, width = 42) {
  vapply(as.character(x), function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

pretty_perturbation <- function(x) {
  data.table::fcase(
    x == "EGFR_single_KO", "EGFR KO",
    x == "ERBB2_single_KO", "ERBB2 KO",
    x == "EGFR_ERBB2_double_KO", "EGFR+ERBB2 KO",
    x == "EGFR_single_OE", "EGFR OE",
    x == "ERBB2_single_OE", "ERBB2 OE",
    x == "EGFR_ERBB2_double_OE", "EGFR+ERBB2 OE",
    default = x
  )
}

mode_from_perturbation <- function(x) {
  ifelse(grepl("_KO$", x), "KO", "OE")
}

clean_dr_table <- function(dt) {
  cn <- colnames(dt)
  if (!"gene" %in% cn) {
    gene_col <- cn[cn %in% c("Gene", "genes", "Genes", "symbol", "Symbol")][1]
    if (is.na(gene_col)) stop("Cannot find gene column.")
    setnames(dt, gene_col, "gene")
  }
  if (!"Z" %in% cn) {
    z_col <- cn[cn %in% c("z", "z_score", "Z_score", "score", "Score")][1]
    if (is.na(z_col)) stop("Cannot find Z column.")
    setnames(dt, z_col, "Z")
  }
  if (!"FDR" %in% cn) {
    fdr_col <- cn[cn %in% c("FDR", "p.adj", "p_adj", "padj", "adj.P.Val", "qvalue", "q_value")][1]
    if (is.na(fdr_col)) stop("Cannot find adjusted p-value / FDR column.")
    setnames(dt, fdr_col, "FDR")
  }
  dt[, Z := as.numeric(Z)]
  dt[, FDR := as.numeric(FDR)]
  dt[, absZ := abs(Z)]
  dt[, neglog10FDR_raw := neglog10(FDR)]
  dt[, neglog10FDR_plot := pmin(neglog10FDR_raw, VOLCANO_Y_CAP)]
  dt[, capped_label := neglog10FDR_raw > VOLCANO_Y_CAP]
  dt[, significant := !is.na(FDR) & FDR < SIGNIFICANT_FDR_CUTOFF & !is.na(Z) & abs(Z) >= SIGNIFICANT_ABSZ_CUTOFF]
  dt[]
}

read_dr <- function(file, pert) {
  dt <- fread(file)
  dt <- clean_dr_table(dt)
  dt[, perturbation := pert]
  dt[, perturb_label := pretty_perturbation(pert)]
  dt[, mode := mode_from_perturbation(pert)]
  dt
}

# =============================================================================
# Enrichment helpers
# =============================================================================

run_enrichment <- function(genes, universe_genes = NULL, top_n = 10) {
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  if (length(genes) < 5) {
    return(list(ok = FALSE, reason = "Too few significant genes for enrichment.", dt = data.table()))
  }
  if (!(HAS_CLUSTERPROFILER && HAS_ORGDB)) {
    return(list(ok = FALSE, reason = "clusterProfiler/org.Hs.eg.db not available.", dt = data.table()))
  }

  suppressMessages({
    eg <- tryCatch(
      bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
      error = function(e) NULL
    )
  })
  if (is.null(eg) || nrow(eg) < 5) {
    return(list(ok = FALSE, reason = "Too few SYMBOL-to-ENTREZ mappings.", dt = data.table()))
  }

  universe_entrez <- NULL
  if (!is.null(universe_genes)) {
    universe_genes <- unique(as.character(universe_genes))
    universe_genes <- universe_genes[!is.na(universe_genes) & universe_genes != ""]
    if (length(universe_genes) > 0) {
      suppressMessages({
        universe_map <- tryCatch(
          bitr(universe_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db),
          error = function(e) NULL
        )
      })
      if (!is.null(universe_map) && nrow(universe_map) > 0) {
        universe_entrez <- unique(universe_map$ENTREZID)
      }
    }
  }

  enrich_list <- list()

  ego <- tryCatch(
    enrichGO(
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
    tmp <- as.data.table(as.data.frame(ego))
    tmp[, source := "GO_BP"]
    enrich_list[[length(enrich_list) + 1]] <- tmp
  }

  ekegg <- tryCatch(
    enrichKEGG(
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
    tmp <- as.data.table(as.data.frame(ekegg))
    tmp[, source := "KEGG"]
    enrich_list[[length(enrich_list) + 1]] <- tmp
  }

  if (length(enrich_list) == 0) {
    return(list(ok = FALSE, reason = "No enriched terms passed thresholds.", dt = data.table()))
  }

  res <- rbindlist(enrich_list, fill = TRUE)

  res[, GeneRatio_num := {
    gr <- as.character(GeneRatio)
    sapply(strsplit(gr, "/"), function(x) {
      if (length(x) == 2) as.numeric(x[1]) / as.numeric(x[2]) else NA_real_
    })
  }]
  res[, neglog10_padj := neglog10(p.adjust)]
  res[, broad_disease_kegg := source == "KEGG" & grepl(DISEASE_KEGG_REGEX, Description, ignore.case = TRUE)]

  # Full enrichment result is returned unfiltered for Supplementary Tables.
  setorder(res, source, p.adjust, -Count, -GeneRatio_num)
  list(ok = TRUE, reason = "OK", dt = res)
}

make_enrichment_dotplot <- function(enrich_res, title, top_n_per_source = ENRICH_TOP_N_PER_SOURCE,
                                    filter_broad_disease_kegg = FILTER_BROAD_DISEASE_KEGG) {
  if (!isTRUE(enrich_res$ok) || nrow(enrich_res$dt) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.62, label = title, size = 4.4, fontface = "bold") +
        annotate("text", x = 0.5, y = 0.44, label = enrich_res$reason, size = 3.3, color = "grey35") +
        coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
        theme_void()
    )
  }

  dt <- copy(enrich_res$dt)

  # Strict academic default: visualize statistically top-ranked terms by adjusted P value.
  # Optional broad disease-category KEGG filtering affects the plot only, never the exported tables.
  if (isTRUE(filter_broad_disease_kegg)) {
    dt_plot <- dt[broad_disease_kegg != TRUE]
    if (nrow(dt_plot) >= min(3, top_n_per_source)) dt <- dt_plot
  }

  setorder(dt, source, p.adjust, -Count, -GeneRatio_num)
  dt <- dt[, head(.SD, top_n_per_source), by = source]
  dt[, Description_wrapped := wrap_text(Description, width = 38)]
  dt[, term := factor(Description_wrapped, levels = rev(unique(Description_wrapped)))]

  ggplot(dt, aes(x = GeneRatio_num, y = term)) +
    geom_point(aes(size = Count, color = neglog10_padj)) +
    facet_wrap(~ source, scales = "free_y", ncol = 1) +
    scale_color_gradient(low = "#2C7FB8", high = "#D7301F", name = expression(-log[10]("adj.P"))) +
    scale_size_continuous(range = c(2.0, 5.2), name = "Count") +
    labs(
      title = title,
      subtitle = "Top-ranked terms by adjusted P value",
      x = "Gene ratio",
      y = NULL
    ) +
    standard_theme(base_size = 9.5) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 8.5, color = "grey35"),
      strip.text = element_text(face = "bold"),
      axis.text.y = element_text(size = 7.8, lineheight = 0.9),
      legend.position = "right",
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.2)
    )
}


# Fallback when clusterProfiler is unavailable:
# Use existing pathway summary as a pathway-bubble panel for each perturbation.
make_custom_pathway_bubble <- function(path_dt, perturb, title) {
  selected <- c("EGFR_ERBB_RTK", "MAPK_ERK", "Cell_cycle_E2F_G2M", "Myogenesis", "Mesoderm_like_EMT")
  dt <- copy(path_dt[perturbation == perturb & pathway %in% selected])
  if (nrow(dt) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.6, label = title, size = 4.5, fontface = "bold") +
        annotate("text", x = 0.5, y = 0.42, label = "No pathway-summary rows found.", size = 3.3, color = "grey35") +
        coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
        theme_void()
    )
  }
  dt[, combined_sig := pmin(fifelse(is.na(wilcox_FDR), 1, wilcox_FDR),
                             fifelse(is.na(fisher_FDR), 1, fisher_FDR))]
  dt[, neglog10_sig := neglog10(combined_sig)]
  dt[, pathway := factor(pathway, levels = rev(selected))]
  dt[, mean_Z_abs := abs(mean_Z)]

  ggplot(dt, aes(x = mean_Z_abs, y = pathway)) +
    geom_point(aes(size = neglog10_sig, color = mean_Z_abs)) +
    scale_color_gradient(low = "#B2ABD2", high = "#5E4FA2", name = "|mean Z|") +
    scale_size_continuous(range = c(2, 6), name = expression(-log[10]("FDR"))) +
    labs(title = title, subtitle = "Custom pathway summary used as enrichment-like fallback.",
         x = "Pathway perturbation |mean Z|", y = NULL) +
    standard_theme(base_size = 9.5) +
    theme(axis.text.y = element_text(size = 8.5))
}

# =============================================================================
# Read data
# =============================================================================

message("Reading perturbation summary...")
summary_dt <- fread(summary_file)
summary_dt[, mode := mode_from_perturbation(perturbation)]
summary_dt[, perturb_label := pretty_perturbation(perturbation)]
summary_dt[, perturb_label := factor(
  perturb_label,
  levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE")
)]
fwrite(summary_dt, file.path(TABLE_DIR, "Figure4_summary_all_malignant.tsv"), sep = "\t")

message("Reading differential regulation tables...")
dr_list <- lapply(names(dr_files), function(nm) read_dr(dr_files[[nm]], nm))
names(dr_list) <- names(dr_files)
all_dr <- rbindlist(dr_list, fill = TRUE)

all_dr[, perturb_label := factor(
  perturb_label,
  levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE")
)]
fwrite(all_dr, file.path(TABLE_DIR, "Figure4_all_differential_regulation_all_malignant.tsv"), sep = "\t")

message("Reading pathway summary...")
path_dt <- fread(pathway_summary_file)
path_all <- path_dt[context == "All_malignant"]
if (nrow(path_all) == 0) stop("No All_malignant rows found in pathway summary.")

path_all[, perturb_label := pretty_perturbation(perturbation)]
path_all[, perturb_label := factor(
  perturb_label,
  levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE")
)]
path_all[, mean_Z_abs := abs(mean_Z)]
path_all[, combined_sig := pmin(fifelse(is.na(wilcox_FDR), 1, wilcox_FDR),
                                 fifelse(is.na(fisher_FDR), 1, fisher_FDR))]
path_all[, neglog10_sig := neglog10(combined_sig)]
fwrite(path_all, file.path(TABLE_DIR, "Figure4_pathway_summary_all_malignant.tsv"), sep = "\t")

all_genes_universe <- unique(all_dr$gene)

# =============================================================================
# Panel A: colorful workflow
# =============================================================================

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
arrow_df <- data.frame(x = c(1.65, 3.65, 5.65, 7.65, 9.65), xend = c(2.35, 4.35, 6.35, 8.35, 10.35),
                       y = 1, yend = 1)

pA <- ggplot() +
  geom_segment(data = arrow_df, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.18, "cm")),
               linewidth = 0.5, color = "grey20") +
  geom_label(data = workflow_df,
             aes(x = x, y = y, label = label, fill = fill),
             linewidth = 0.25, color = "black", size = 3.6) +
  scale_fill_identity() +
  annotate("text", x = 6, y = 0.55,
           label = "Interpretation focuses on GRN-level perturbation magnitude rather than direct expression direction.",
           size = 3.2, color = "grey35") +
  coord_cartesian(xlim = c(0.2, 11.8), ylim = c(0.35, 1.35), clip = "off") +
  theme_void(base_size = 11) +
  ggtitle("Fig. 4A  All-malignant EGFR/ERBB2 virtual perturbation workflow") +
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 13))
save_plot(pA, "Figure4A_workflow", MAIN_DIR, width = 11.2, height = 2.7)

# =============================================================================
# Volcano plot helper
# =============================================================================

make_single_volcano <- function(dt, title, top_n = 9) {
  plot_dt <- copy(dt)
  plot_dt[, significance := ifelse(significant, "Significant", "Not significant")]
  top_labels <- unique(c("EGFR", "ERBB2",
                         plot_dt[significant == TRUE][order(FDR, -absZ)][1:min(top_n, .N)]$gene))
  plot_dt[, label := ifelse(gene %in% top_labels & significant == TRUE, gene, "")]

  ymax <- VOLCANO_Y_CAP
  p <- ggplot(plot_dt, aes(x = Z, y = neglog10FDR_plot)) +
    geom_point(aes(color = significance), size = 1.2, alpha = 0.78) +
    geom_hline(yintercept = -log10(SIGNIFICANT_FDR_CUTOFF), linetype = "dashed", color = "#D95F02", linewidth = 0.35) +
    geom_vline(xintercept = 0, linetype = "dotted", color = "grey55", linewidth = 0.3) +
    scale_color_manual(values = c("Not significant" = "grey70", "Significant" = "#E64B35")) +
    scale_y_continuous(limits = c(0, ymax), expand = expansion(mult = c(0.02, 0.08))) +
    labs(title = title,
         subtitle = paste0("Each point represents one gene. Significant perturbed genes: FDR < ",
                           SIGNIFICANT_FDR_CUTOFF, " and |Z| >= ", SIGNIFICANT_ABSZ_CUTOFF,
                           ". -log10(FDR) capped at ", VOLCANO_Y_CAP, "."),
         x = "Perturbation Z score", y = expression(-log[10]("FDR")), color = "Significance") +
    standard_theme(base_size = 10.5) +
    theme(legend.position = "top")

  if (has_pkg("ggrepel")) {
    p <- p + ggrepel::geom_text_repel(aes(label = label), size = 2.7, max.overlaps = Inf,
                                      min.segment.length = 0.05, box.padding = 0.28,
                                      point.padding = 0.1, show.legend = FALSE)
  } else {
    p <- p + geom_text(aes(label = label), size = 2.5, vjust = -0.3, check_overlap = TRUE)
  }
  p
}

# =============================================================================
# Main panels B and C: double KO / double OE volcano + enrichment
# =============================================================================

double_ko_dt <- copy(dr_list[["EGFR_ERBB2_double_KO"]])
double_oe_dt <- copy(dr_list[["EGFR_ERBB2_double_OE"]])

double_ko_enrich <- run_enrichment(
  genes = double_ko_dt[significant == TRUE]$gene,
  universe_genes = all_genes_universe,
  top_n = 10
)
double_oe_enrich <- run_enrichment(
  genes = double_oe_dt[significant == TRUE]$gene,
  universe_genes = all_genes_universe,
  top_n = 10
)

if (nrow(double_ko_enrich$dt) > 0) fwrite(double_ko_enrich$dt, file.path(TABLE_DIR, "Figure4B_double_KO_enrichment.tsv"), sep = "\t")
if (nrow(double_oe_enrich$dt) > 0) fwrite(double_oe_enrich$dt, file.path(TABLE_DIR, "Figure4C_double_OE_enrichment.tsv"), sep = "\t")

pB_volcano <- make_single_volcano(double_ko_dt, "Gene-wise perturbation")
pC_volcano <- make_single_volcano(double_oe_dt, "Gene-wise perturbation")

if (isTRUE(double_ko_enrich$ok)) {
  pB_enrich <- make_enrichment_dotplot(double_ko_enrich, "Top-ranked GO/KEGG enrichment", top_n_per_source = 5)
} else {
  pB_enrich <- make_custom_pathway_bubble(path_all, "EGFR_ERBB2_double_KO", "Pathway-level perturbation summary")
}
if (isTRUE(double_oe_enrich$ok)) {
  pC_enrich <- make_enrichment_dotplot(double_oe_enrich, "Top-ranked GO/KEGG enrichment", top_n_per_source = 5)
} else {
  pC_enrich <- make_custom_pathway_bubble(path_all, "EGFR_ERBB2_double_OE", "Pathway-level perturbation summary")
}

if (has_pkg("patchwork")) {
  pB_main <- (pB_volcano | pB_enrich) +
    plot_annotation(title = "Fig. 4B  EGFR/ERBB2 double-KO perturbation",
                    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0)))
  pC_main <- (pC_volcano | pC_enrich) +
    plot_annotation(title = "Fig. 4C  EGFR/ERBB2 double-OE perturbation",
                    theme = theme(plot.title = element_text(face = "bold", size = 14, hjust = 0)))
} else {
  pB_main <- pB_volcano
  pC_main <- pC_volcano
}
save_plot(pB_main, "Figure4B_double_KO_volcano_enrichment", MAIN_DIR, width = 11.8, height = 4.6)
save_plot(pC_main, "Figure4C_double_OE_volcano_enrichment", MAIN_DIR, width = 11.8, height = 4.6)

# =============================================================================
# Main panel D: selected pathway bar plot
# =============================================================================

# Main figure keeps only pathways with stable pathway-gene overlap and interpretable
# perturbation results. PI3K_AKT_MTOR, Apoptosis_P53 and HDAC_chromatin are kept in
# Supplementary Fig. S5C if they have insufficient overlap in this dataset.
selected_pathways_main <- c("EGFR_ERBB_RTK", "MAPK_ERK", "Cell_cycle_E2F_G2M", "Myogenesis", "Mesoderm_like_EMT")

path_D <- copy(path_all[
  pathway %in% selected_pathways_main &
    perturbation %in% c("EGFR_ERBB2_double_KO", "EGFR_ERBB2_double_OE") &
    n_pathway_genes >= 3 &
    !is.na(mean_Z)
])
if (nrow(path_D) == 0) stop("No selected pathway rows found for double KO/OE after filtering.")

path_D[, pathway := factor(pathway, levels = rev(selected_pathways_main))]
path_D[, perturb_label := factor(perturb_label, levels = c("EGFR+ERBB2 KO", "EGFR+ERBB2 OE"))]
path_D[, direction_group := ifelse(perturb_label == "EGFR+ERBB2 KO", "Double KO", "Double OE")]
path_D[, plot_value := fifelse(direction_group == "Double KO", -mean_Z_abs, mean_Z_abs)]
path_D[, star := fifelse(combined_sig < 0.001, "***",
                         fifelse(combined_sig < 0.01, "**",
                                 fifelse(combined_sig < 0.05, "*", "")))]
fwrite(path_D, file.path(TABLE_DIR, "Figure4D_selected_pathway_barplot_input.tsv"), sep = "\t")

pD <- ggplot(path_D, aes(x = plot_value, y = pathway, fill = direction_group)) +
  geom_col(width = 0.72, color = "grey25", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype = "solid", color = "grey40", linewidth = 0.4) +
  geom_text(aes(label = star, x = plot_value + ifelse(plot_value >= 0, 0.18, -0.18)),
            size = 3.2, color = "black") +
  scale_fill_manual(values = c("Double KO" = "#4C78A8", "Double OE" = "#E15759")) +
  labs(title = "Fig. 4D  Selected pathway-level perturbation after EGFR/ERBB2 double perturbation",
       subtitle = "KO is shown to the left and OE to the right; bar length indicates |mean Z|. Asterisks denote pathway significance.",
       x = "Pathway perturbation magnitude",
       y = NULL, fill = NULL) +
  standard_theme(base_size = 10.8) +
  theme(legend.position = "top")
save_plot(pD, "Figure4D_selected_pathway_barplot", MAIN_DIR, width = 10.2, height = 4.6)

# =============================================================================
# Main panel E: representative genes bubble plot
# =============================================================================

gene_rank <- all_dr[significant == TRUE, .(
  max_abs_Z = max(absZ, na.rm = TRUE),
  best_FDR = min(FDR, na.rm = TRUE),
  n_models = uniqueN(perturbation)
), by = gene]

priority_genes <- c("EGFR", "ERBB2", "COL1A1", "COL1A2", "COL3A1", "FOS", "FOSB",
                    "NR4A1", "DLC1", "BICC1", "EMP1", "ERRFI1")

gene_keep <- unique(c(priority_genes[priority_genes %in% gene_rank$gene],
                      gene_rank[order(-n_models, best_FDR, -max_abs_Z)]$gene))
gene_keep <- gene_keep[1:min(length(gene_keep), 12)]

bubble_dt <- copy(all_dr[gene %in% gene_keep])
bubble_dt[, gene := factor(gene, levels = rev(gene_keep))]
bubble_dt[, perturb_label := factor(perturb_label,
                                    levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE"))]
bubble_dt[, neglog10FDR_size := pmin(neglog10FDR_raw, 100)]
fwrite(bubble_dt, file.path(TABLE_DIR, "Figure4E_representative_gene_bubble_input.tsv"), sep = "\t")

pE <- ggplot(bubble_dt, aes(x = perturb_label, y = gene)) +
  geom_point(aes(size = neglog10FDR_size, color = pmin(absZ, 10), alpha = significant)) +
  scale_color_gradient(low = "#16324F", high = "#5DA5DA", name = "Perturbation |Z|\n(capped at 10)") +
  scale_size_continuous(range = c(0.8, 7.0), name = "-log10(FDR)\n(capped at 100)") +
  scale_alpha_manual(values = c("FALSE" = 0.2, "TRUE" = 0.95), guide = "none") +
  labs(title = "Fig. 4E  Representative perturbed genes in all malignant nuclei",
       subtitle = "Targets and recurrently perturbed genes are shown across single and double KO/OE models.",
       x = NULL, y = NULL) +
  standard_theme(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "right")
save_plot(pE, "Figure4E_representative_gene_bubbleplot", MAIN_DIR, width = 8.6, height = 5.1)

# =============================================================================
# Main panel F: mechanism scheme
# =============================================================================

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

pF <- ggplot() +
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
save_plot(pF, "Figure4F_mechanism_scheme", MAIN_DIR, width = 10.3, height = 4.3)

# =============================================================================
# Supplementary S5A: single KO complete gene-wise perturbation + enrichment
# =============================================================================

single_ko_names <- c("EGFR_single_KO", "ERBB2_single_KO")
single_ko_plots <- list()
single_ko_enrichment_tables <- list()

for (nm in single_ko_names) {
  dt <- copy(dr_list[[nm]])
  lab <- pretty_perturbation(nm)
  enrich_res <- run_enrichment(dt[significant == TRUE]$gene, universe_genes = all_genes_universe, top_n = 10)
  if (nrow(enrich_res$dt) > 0) single_ko_enrichment_tables[[lab]] <- enrich_res$dt
  p_v <- make_single_volcano(dt, paste0(lab, " gene-wise perturbation"))
  if (isTRUE(enrich_res$ok)) {
    p_e <- make_enrichment_dotplot(enrich_res, paste0(lab, " top-ranked enrichment"), top_n_per_source = 4)
  } else {
    p_e <- make_custom_pathway_bubble(path_all, nm, paste0(lab, " pathway summary"))
  }
  if (has_pkg("patchwork")) {
    single_ko_plots[[lab]] <- p_v | p_e
  } else {
    single_ko_plots[[lab]] <- p_v
  }
}
if (length(single_ko_enrichment_tables) > 0) {
  ko_enr_dt <- rbindlist(lapply(names(single_ko_enrichment_tables), function(nm) {
    x <- copy(as.data.table(single_ko_enrichment_tables[[nm]])); x[, model := nm]; x
  }), fill = TRUE)
  fwrite(ko_enr_dt, file.path(TABLE_DIR, "FigureS5A_single_KO_enrichment.tsv"), sep = "\t")
}
if (has_pkg("patchwork")) {
  pS5A <- wrap_plots(single_ko_plots, ncol = 1) +
    plot_annotation(title = "Figure S5A  Complete single-KO gene-wise perturbation and enrichment")
} else {
  pS5A <- single_ko_plots[[1]]
}
save_plot(pS5A, "FigureS5A_single_KO_gene_perturbation_enrichment", SUPP_DIR, width = 12, height = 8.5)

# =============================================================================
# Supplementary S5B: single OE complete gene-wise perturbation + enrichment
# =============================================================================

single_oe_names <- c("EGFR_single_OE", "ERBB2_single_OE")
single_oe_plots <- list()
single_oe_enrichment_tables <- list()

for (nm in single_oe_names) {
  dt <- copy(dr_list[[nm]])
  lab <- pretty_perturbation(nm)
  enrich_res <- run_enrichment(dt[significant == TRUE]$gene, universe_genes = all_genes_universe, top_n = 10)
  if (nrow(enrich_res$dt) > 0) single_oe_enrichment_tables[[lab]] <- enrich_res$dt
  p_v <- make_single_volcano(dt, paste0(lab, " gene-wise perturbation"))
  if (isTRUE(enrich_res$ok)) {
    p_e <- make_enrichment_dotplot(enrich_res, paste0(lab, " top-ranked enrichment"), top_n_per_source = 4)
  } else {
    p_e <- make_custom_pathway_bubble(path_all, nm, paste0(lab, " pathway summary"))
  }
  if (has_pkg("patchwork")) {
    single_oe_plots[[lab]] <- p_v | p_e
  } else {
    single_oe_plots[[lab]] <- p_v
  }
}
if (length(single_oe_enrichment_tables) > 0) {
  oe_enr_dt <- rbindlist(lapply(names(single_oe_enrichment_tables), function(nm) {
    x <- copy(as.data.table(single_oe_enrichment_tables[[nm]])); x[, model := nm]; x
  }), fill = TRUE)
  fwrite(oe_enr_dt, file.path(TABLE_DIR, "FigureS5B_single_OE_enrichment.tsv"), sep = "\t")
}
if (has_pkg("patchwork")) {
  pS5B <- wrap_plots(single_oe_plots, ncol = 1) +
    plot_annotation(title = "Figure S5B  Complete single-OE gene-wise perturbation and enrichment")
} else {
  pS5B <- single_oe_plots[[1]]
}
save_plot(pS5B, "FigureS5B_single_OE_gene_perturbation_enrichment", SUPP_DIR, width = 12, height = 8.5)

# =============================================================================
# Supplementary S5C: full pathway heatmap
# =============================================================================

all_pathways <- unique(path_all$pathway)
path_heat <- copy(path_all)
path_heat[, pathway := factor(pathway, levels = rev(all_pathways))]
path_heat[, perturb_label := factor(perturb_label,
                                    levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE"))]
path_heat[, star := fifelse(combined_sig < 0.001, "***",
                            fifelse(combined_sig < 0.01, "**",
                                    fifelse(combined_sig < 0.05, "*", "")))]
path_heat[, show_value := fifelse(n_pathway_genes >= 3, mean_Z, NA_real_)]

pS5C <- ggplot(path_heat, aes(x = perturb_label, y = pathway)) +
  geom_tile(aes(fill = show_value), color = "white", linewidth = 0.35) +
  geom_tile(data = path_heat[n_pathway_genes < 3], fill = "grey70", color = "white", linewidth = 0.35) +
  geom_text(aes(label = star), size = 2.8) +
  scale_fill_gradient2(low = "#D8C6BC", mid = "#F4F4F4", high = "#5E4FA2",
                       midpoint = 0, na.value = "grey70", name = "Mean perturbation Z") +
  labs(title = "Figure S5C  Full pathway perturbation heatmap across all all-malignant EGFR/ERBB2 KO/OE models",
       subtitle = "Grey tiles indicate insufficient pathway-gene overlap (n < 3).",
       x = NULL, y = NULL) +
  standard_theme(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid = element_blank())
save_plot(pS5C, "FigureS5C_full_pathway_heatmap", SUPP_DIR, width = 10.5, height = 6.8)

# =============================================================================
# Supplementary S5D: all significant perturbed genes table / plot
# =============================================================================

sig_all <- copy(all_dr[significant == TRUE])
setorder(sig_all, perturb_label, FDR, -absZ)
fwrite(sig_all, file.path(TABLE_DIR, "FigureS5D_all_significant_perturbed_genes.tsv"), sep = "\t")

sig_rank <- sig_all[, .(
  n_models = uniqueN(perturbation),
  best_FDR = min(FDR, na.rm = TRUE),
  max_abs_Z = max(absZ, na.rm = TRUE)
), by = gene][order(-n_models, best_FDR, -max_abs_Z)]

sig_genes_keep <- sig_rank$gene[1:min(20, nrow(sig_rank))]
sig_plot_dt <- copy(sig_all[gene %in% sig_genes_keep])
sig_plot_dt[, gene := factor(gene, levels = rev(sig_genes_keep))]
sig_plot_dt[, perturb_label := factor(perturb_label,
                                      levels = c("EGFR KO", "ERBB2 KO", "EGFR+ERBB2 KO", "EGFR OE", "ERBB2 OE", "EGFR+ERBB2 OE"))]
sig_plot_dt[, neglog10FDR_size := pmin(neglog10FDR_raw, 100)]

pS5D <- ggplot(sig_plot_dt, aes(x = perturb_label, y = gene)) +
  geom_point(aes(size = neglog10FDR_size, color = pmin(absZ, 10))) +
  scale_color_gradient(low = "#132B43", high = "#56B1F7", name = "Perturbation |Z|\n(capped at 10)") +
  scale_size_continuous(range = c(1, 7.2), name = "-log10(FDR)\n(capped at 100)") +
  labs(title = "Figure S5D  Recurrently significant perturbed genes across all all-malignant EGFR/ERBB2 KO/OE models",
       subtitle = "The full significant-gene table is exported as TSV.",
       x = NULL, y = NULL) +
  standard_theme(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot(pS5D, "FigureS5D_all_significant_gene_plot", SUPP_DIR, width = 9.4, height = 6.2)

# =============================================================================
# Combined main and supplementary layouts
# =============================================================================

if (has_pkg("patchwork")) {
  message("Generating combined layouts...")

  # Put Fig. 4E and Fig. 4F vertically to prevent legend/title overlap.
  main_combined <- pA / pB_main / pC_main / pD / pE / pF +
    plot_layout(heights = c(0.55, 1.15, 1.15, 0.92, 1.05, 0.9))
  save_plot(main_combined, "Figure4_main_combined_FINAL_ranked_enrichment", COMBINED_DIR,
            width = 12.5, height = 21)

  supp_combined <- patchwork::wrap_elements(panel = pS5A) /
    patchwork::wrap_elements(panel = pS5B) /
    patchwork::wrap_elements(panel = pS5C) /
    patchwork::wrap_elements(panel = pS5D) +
    plot_layout(heights = c(1.1, 1.1, 0.9, 0.9))
  save_plot(supp_combined, "FigureS5_combined_FINAL_ranked_enrichment", COMBINED_DIR,
            width = 12.5, height = 23)
}

# =============================================================================
# Visualization notes for enrichment
# =============================================================================

enrichment_note <- c(
  "Enrichment visualization rule:",
  "1. GO_BP and KEGG terms are ranked by Benjamini-Hochberg adjusted P value.",
  "2. The displayed terms are not prioritized by expected mechanism.",
  "3. Full enrichment tables are exported without broad disease-category filtering.",
  paste0("4. Broad disease-category KEGG term filtering for plots: ", FILTER_BROAD_DISEASE_KEGG, ".")
)
writeLines(enrichment_note, file.path(OUT_DIR, "enrichment_visualization_note.txt"))

# =============================================================================
# Manifest
# =============================================================================

manifest <- data.table(file = list.files(OUT_DIR, recursive = TRUE, full.names = TRUE))
manifest[, size_bytes := file.info(file)$size]
fwrite(manifest, file.path(OUT_DIR, "Figure4_FINAL_ranked_enrichment_manifest.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo_Figure4_FINAL_ranked_enrichment.txt"))

message("\nDONE. Figure 4 FINAL ranked-enrichment outputs saved to:")
message("  Main figure: ", MAIN_DIR)
message("  Supplementary figure: ", SUPP_DIR)
message("  Combined: ", COMBINED_DIR)
message("  Tables: ", TABLE_DIR)
message("  Manifest: ", file.path(OUT_DIR, "Figure4_FINAL_ranked_enrichment_manifest.tsv"))

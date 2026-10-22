#!/home/yuhui.bai/miniconda3/envs/infercnv_env/bin/Rscript

options(stringsAsFactors = FALSE)
options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(png)
  library(grid)
  library(scales)
})

PROJECT_DIR <- Sys.getenv("PROJECT_DIR", "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260703 data")
BASE_DIR <- Sys.getenv("FIG4_OUT_DIR", file.path(PROJECT_DIR, "scTenifoldKnk/result/Figure4_developmental_KO_OE"))
REF19_DIR <- file.path(BASE_DIR, "19_Figure4_S5_matched_to_17_ranked_enrichment")
OUT_DIR <- file.path(BASE_DIR, "37_Figure4E_targetfirst_top10_S5D_top20_replace_combined_fixed")
OUT_MAIN <- file.path(OUT_DIR, "main_figure")
OUT_SUPP <- file.path(OUT_DIR, "supplementary_figure")
OUT_COMB <- file.path(OUT_DIR, "combined")
OUT_TAB <- file.path(OUT_DIR, "tables")

for (d in c(OUT_DIR, OUT_MAIN, OUT_SUPP, OUT_COMB, OUT_TAB)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("PROJECT_DIR:", PROJECT_DIR, "\n")
cat("BASE_DIR   :", BASE_DIR, "\n")
cat("REF19_DIR  :", REF19_DIR, "\n")
cat("OUT_DIR    :", OUT_DIR, "\n\n")

MERGED_FILE <- file.path(
  REF19_DIR,
  "tables",
  "all_gene_wise_perturbation_tables_merged.tsv"
)

if (!file.exists(MERGED_FILE)) {
  stop("Cannot find input table:\n", MERGED_FILE)
}

pick_col <- function(dt, patterns, required = TRUE, label = "column") {
  nms <- names(dt)
  for (pat in patterns) {
    hit <- grep(pat, nms, ignore.case = TRUE, perl = TRUE, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  if (required) {
    stop(
      "Cannot identify ", label, ". Available columns:\n",
      paste(nms, collapse = ", ")
    )
  }
  NA_character_
}

safe_max <- function(x) {
  x <- x[is.finite(x) & !is.na(x)]
  if (length(x) == 0) return(0)
  max(x)
}

safe_sum <- function(x) {
  x <- x[is.finite(x) & !is.na(x)]
  if (length(x) == 0) return(0)
  sum(x)
}

save_plot_dual <- function(plot_obj, file_png, file_pdf, width, height, dpi = 320) {
  ggsave(file_png, plot_obj, width = width, height = height, dpi = dpi,
         bg = "white", limitsize = FALSE)
  ggsave(file_pdf, plot_obj, width = width, height = height,
         bg = "white", limitsize = FALSE)
  cat("Saved:", file_png, "\n")
  cat("Saved:", file_pdf, "\n")
}

img_to_patchwork <- function(img_path) {
  if (!file.exists(img_path)) stop("Cannot find image:\n", img_path)
  img <- png::readPNG(img_path)
  patchwork::wrap_elements(full = grid::rasterGrob(img, interpolate = TRUE))
}

dt <- fread(MERGED_FILE)

gene_col <- pick_col(dt, c("^gene$", "^symbol$", "^gene_symbol$"), label = "gene column")
pert_col <- pick_col(dt, c("^perturbation$", "^model$", "^condition$", "^group$"), label = "perturbation column")
z_col <- pick_col(dt, c("^Z$", "^z$", "zscore", "z_score", "perturbation.*z"), label = "Z-score column")
fdr_col <- pick_col(dt, c("^FDR$", "^p\\.adj$", "^padj$", "^p\\.adjust$", "adj.*p", "qvalue"), label = "FDR column")
neglog_col <- pick_col(dt, c("^neg_log10_FDR$", "neg.*log10.*fdr"),
                       required = FALSE, label = "stored -log10(FDR) column")

std <- data.table(
  gene = as.character(dt[[gene_col]]),
  perturbation = as.character(dt[[pert_col]]),
  Z = suppressWarnings(as.numeric(dt[[z_col]])),
  FDR = suppressWarnings(as.numeric(dt[[fdr_col]]))
)

if (!is.na(neglog_col)) {
  std[, stored_neglog10FDR := suppressWarnings(as.numeric(dt[[neglog_col]]))]
} else {
  std[, stored_neglog10FDR := NA_real_]
}

std <- std[
  !is.na(gene) & nzchar(gene) &
  !is.na(perturbation) &
  !is.na(Z) &
  !is.na(FDR)
]

perturb_order <- c(
  "EGFR_single_KO",
  "ERBB2_single_KO",
  "EGFR_ERBB2_double_KO",
  "EGFR_single_OE",
  "ERBB2_single_OE",
  "EGFR_ERBB2_double_OE"
)

perturb_label_map <- c(
  "EGFR_single_KO"       = "EGFR KO",
  "ERBB2_single_KO"      = "ERBB2 KO",
  "EGFR_ERBB2_double_KO" = "EGFR+ERBB2 KO",
  "EGFR_single_OE"       = "EGFR OE",
  "ERBB2_single_OE"      = "ERBB2 OE",
  "EGFR_ERBB2_double_OE" = "EGFR+ERBB2 OE"
)

std <- std[perturbation %in% perturb_order]
std[, perturb_label := factor(
  perturb_label_map[perturbation],
  levels = perturb_label_map[perturb_order]
)]
std[, absZ := abs(Z)]

std[, neglog10FDR_display := fifelse(
  is.finite(stored_neglog10FDR) & !is.na(stored_neglog10FDR),
  stored_neglog10FDR,
  fifelse(FDR <= 0, 300, -log10(FDR))
)]

std[
  !is.finite(neglog10FDR_display) |
  is.na(neglog10FDR_display) |
  neglog10FDR_display < 0,
  neglog10FDR_display := 0
]

std[, significant := FDR < 0.05 & absZ >= 1]

setorder(std, perturbation, gene, -neglog10FDR_display, -absZ)
std <- std[, .SD[1], by = .(perturbation, gene)]

rank_dt <- std[, .(
  n_sig_models = sum(significant, na.rm = TRUE),
  sum_absZ_sig = safe_sum(absZ[significant]),
  max_neglog10FDR = safe_max(neglog10FDR_display[significant]),
  max_absZ = safe_max(absZ[significant])
), by = gene]

setorder(rank_dt, -n_sig_models, -sum_absZ_sig, -max_neglog10FDR, -max_absZ, gene)
rank_dt[, objective_rank := seq_len(.N)]
rank_dt_nonzero <- rank_dt[n_sig_models > 0]

fig4e_targets <- c("EGFR", "ERBB2")
fig4e_other_candidates <- rank_dt_nonzero[!gene %in% fig4e_targets, gene]
if (length(fig4e_other_candidates) < 8) {
  stop("Fewer than 8 non-target significant genes were available for Figure 4E.")
}
fig4e_genes <- c(fig4e_targets, fig4e_other_candidates[1:8])

if (nrow(rank_dt_nonzero) < 20) {
  stop("Fewer than 20 significant genes were available for Figure S5D.")
}
figS5d_genes <- rank_dt_nonzero$gene[1:20]

fwrite(rank_dt, file.path(OUT_TAB, "gene_objective_ranking_all_models.tsv"), sep = "\t")

fwrite(
  data.table(
    display_order = seq_along(fig4e_genes),
    gene = fig4e_genes,
    display_class = c(rep("Predefined target", 2), rep("Objective ranking", 8))
  ),
  file.path(OUT_TAB, "Figure4E_targetfirst_top10_gene_list.tsv"),
  sep = "\t"
)

fwrite(
  data.table(
    display_order = seq_along(figS5d_genes),
    gene = figS5d_genes
  ),
  file.path(OUT_TAB, "FigureS5D_top20_gene_list.tsv"),
  sep = "\t"
)

prepare_plot_data <- function(selected_genes) {
  grid_dt <- CJ(gene = selected_genes, perturbation = perturb_order, unique = TRUE)

  x <- merge(
    grid_dt,
    std[
      gene %in% selected_genes,
      .(gene, perturbation, Z, FDR, absZ, neglog10FDR_display, significant)
    ],
    by = c("gene", "perturbation"),
    all.x = TRUE
  )

  x[is.na(Z), Z := 0]
  x[is.na(FDR), FDR := 1]
  x[is.na(absZ), absZ := 0]
  x[is.na(neglog10FDR_display), neglog10FDR_display := 0]
  x[is.na(significant), significant := FALSE]

  x[, perturb_label := factor(
    perturb_label_map[perturbation],
    levels = perturb_label_map[perturb_order]
  )]

  x[, gene_f := factor(gene, levels = rev(selected_genes))]
  x[]
}

plot_dt_4E <- prepare_plot_data(fig4e_genes)
plot_dt_S5D <- prepare_plot_data(figS5d_genes)

fwrite(plot_dt_4E, file.path(OUT_TAB, "Figure4E_plot_data.tsv"), sep = "\t")
fwrite(plot_dt_S5D, file.path(OUT_TAB, "FigureS5D_plot_data.tsv"), sep = "\t")

global_z_max <- max(c(plot_dt_4E$absZ, plot_dt_S5D$absZ), na.rm = TRUE)
global_fdr_max <- max(c(
  plot_dt_4E$neglog10FDR_display,
  plot_dt_S5D$neglog10FDR_display
), na.rm = TRUE)

if (!is.finite(global_z_max) || global_z_max <= 0) global_z_max <- 1
if (!is.finite(global_fdr_max) || global_fdr_max <= 0) global_fdr_max <- 1

color_breaks <- pretty(c(0, global_z_max), n = 5)
color_breaks <- color_breaks[
  color_breaks >= 0 & color_breaks <= global_z_max
]

size_breaks <- c(0, 25, 50, 100, 200, 300)
size_breaks <- size_breaks[size_breaks <= max(300, global_fdr_max)]

make_bubble_plot <- function(
    plot_dt,
    title,
    subtitle,
    max_point_size,
    plot_height_class = c("main", "supp")
) {
  plot_height_class <- match.arg(plot_height_class)

  if (plot_height_class == "main") {
    title_size <- 15.5
    subtitle_size <- 9.0
    x_size <- 9.2
    y_size <- 10.4
    legend_title_size <- 9.0
    legend_text_size <- 8.2
  } else {
    title_size <- 14.0
    subtitle_size <- 8.2
    x_size <- 8.8
    y_size <- 8.7
    legend_title_size <- 8.5
    legend_text_size <- 7.8
  }

  ggplot(plot_dt, aes(x = perturb_label, y = gene_f)) +
    geom_point(
      size = 0.78,
      shape = 21,
      fill = "#F2F5F7",
      colour = "#D2DAE0",
      stroke = 0.18
    ) +
    geom_point(
      data = plot_dt[neglog10FDR_display > 0],
      aes(size = neglog10FDR_display, fill = absZ),
      shape = 21,
      colour = "#244A64",
      stroke = 0.20,
      alpha = 0.97
    ) +
    scale_fill_gradientn(
      colours = c("#EDF6FC", "#B8D8ED", "#74AFD5", "#347FB8", "#0A3B69"),
      values = scales::rescale(
        c(
          0,
          global_z_max * 0.15,
          global_z_max * 0.35,
          global_z_max * 0.65,
          global_z_max
        ),
        from = c(0, global_z_max)
      ),
      limits = c(0, global_z_max),
      breaks = color_breaks,
      labels = scales::label_number(accuracy = 0.1),
      oob = scales::squish,
      name = "Perturbation |Z|\n(raw)"
    ) +
    scale_size_area(
      max_size = max_point_size,
      limits = c(0, max(300, global_fdr_max)),
      breaks = size_breaks,
      labels = scales::label_number(accuracy = 0.1),
      name = expression(-log[10](FDR)~"(raw display)")
    ) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.major = element_line(colour = "#DCE2E6", linewidth = 0.34),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "#5F5F5F", fill = NA, linewidth = 0.48),
      axis.text.x = element_text(
        angle = 42, hjust = 1, vjust = 1,
        size = x_size, colour = "black"
      ),
      axis.text.y = element_text(size = y_size, colour = "black"),
      plot.title = element_text(
        face = "bold", size = title_size, hjust = 0,
        margin = margin(b = 2)
      ),
      plot.subtitle = element_text(
        size = subtitle_size, colour = "#4B4B4B",
        hjust = 0, margin = margin(b = 5)
      ),
      legend.position = "right",
      legend.box = "vertical",
      legend.title = element_text(face = "bold", size = legend_title_size),
      legend.text = element_text(size = legend_text_size, colour = "black"),
      legend.key.height = unit(0.50, "cm"),
      legend.key.width = unit(0.46, "cm"),
      legend.spacing.y = unit(0.10, "cm"),
      plot.margin = margin(6, 8, 6, 6)
    ) +
    guides(
      fill = guide_colourbar(
        order = 1,
        barheight = unit(4.1, "cm"),
        barwidth = unit(0.46, "cm"),
        frame.colour = "#666666",
        ticks.colour = "#666666"
      ),
      size = guide_legend(
        order = 2,
        override.aes = list(
          fill = "black",
          colour = "black",
          stroke = 0,
          alpha = 1
        )
      )
    )
}

p4E <- make_bubble_plot(
  plot_dt = plot_dt_4E,
  title = "Fig. 4E  Representative perturbed genes in all malignant nuclei",
  subtitle = paste0(
    "EGFR and ERBB2 are displayed first as predefined targets; ",
    "the remaining eight genes are ranked objectively."
  ),
  max_point_size = 10.3,
  plot_height_class = "main"
)

pS5D <- make_bubble_plot(
  plot_dt = plot_dt_S5D,
  title = paste0(
    "Figure S5D  Top 20 recurrently significant perturbed genes ",
    "across EGFR/ERBB2 KO/OE models"
  ),
  subtitle = paste0(
    "Genes are strictly ranked by significant-model recurrence, cumulative |Z|, ",
    "maximum -log10(FDR), and maximum |Z|."
  ),
  max_point_size = 8.6,
  plot_height_class = "supp"
)

FIG4E_PNG <- file.path(OUT_MAIN, "Figure4E_targetfirst_top10_raw.png")
FIG4E_PDF <- file.path(OUT_MAIN, "Figure4E_targetfirst_top10_raw.pdf")
S5D_PNG <- file.path(OUT_SUPP, "FigureS5D_objective_top20_raw.png")
S5D_PDF <- file.path(OUT_SUPP, "FigureS5D_objective_top20_raw.pdf")

save_plot_dual(p4E, FIG4E_PNG, FIG4E_PDF, width = 10.8, height = 5.35, dpi = 450)
save_plot_dual(pS5D, S5D_PNG, S5D_PDF, width = 11.2, height = 8.7, dpi = 450)

FIG4A_PATH <- file.path(REF19_DIR, "main_figure", "Figure4A_workflow.png")
FIG4B_PATH <- file.path(REF19_DIR, "main_figure", "Figure4B_double_KO_volcano_enrichment.png")
FIG4C_PATH <- file.path(REF19_DIR, "main_figure", "Figure4C_double_OE_volcano_enrichment.png")
FIG4D_PATH <- file.path(REF19_DIR, "main_figure", "Figure4D_selected_pathway_barplot.png")
FIG4F_PATH <- file.path(REF19_DIR, "main_figure", "Figure4F_mechanism_scheme.png")

combined_Figure4 <- (
  img_to_patchwork(FIG4A_PATH) /
  img_to_patchwork(FIG4B_PATH) /
  img_to_patchwork(FIG4C_PATH) /
  img_to_patchwork(FIG4D_PATH) /
  (p4E | img_to_patchwork(FIG4F_PATH))
) + plot_layout(
  heights = c(0.88, 2.30, 2.30, 1.70, 1.92),
  widths = c(1.12, 0.88)
)

FIG4_COMBINED_PNG <- file.path(
  OUT_COMB,
  "Figure4_main_combined_updated_Figure4E_targetfirst_top10.png"
)

FIG4_COMBINED_PDF <- file.path(
  OUT_COMB,
  "Figure4_main_combined_updated_Figure4E_targetfirst_top10.pdf"
)

save_plot_dual(
  combined_Figure4,
  FIG4_COMBINED_PNG,
  FIG4_COMBINED_PDF,
  width = 14.5,
  height = 21.5,
  dpi = 340
)

S5A_PATH <- file.path(
  REF19_DIR,
  "supplementary_figure",
  "FigureS5A_single_KO_gene_perturbation_enrichment.png"
)

S5B_PATH <- file.path(
  REF19_DIR,
  "supplementary_figure",
  "FigureS5B_single_OE_gene_perturbation_enrichment.png"
)

S5C_PATH <- file.path(
  REF19_DIR,
  "supplementary_figure",
  "FigureS5C_full_pathway_heatmap.png"
)

combined_FigureS5 <- (
  img_to_patchwork(S5A_PATH) /
  img_to_patchwork(S5B_PATH) /
  img_to_patchwork(S5C_PATH) /
  pS5D
) + plot_layout(
  heights = c(2.45, 2.45, 1.70, 2.35)
)

S5_COMBINED_PNG <- file.path(
  OUT_COMB,
  "FigureS5_combined_updated_FigureS5D_objective_top20.png"
)

S5_COMBINED_PDF <- file.path(
  OUT_COMB,
  "FigureS5_combined_updated_FigureS5D_objective_top20.pdf"
)

save_plot_dual(
  combined_FigureS5,
  S5_COMBINED_PNG,
  S5_COMBINED_PDF,
  width = 14.5,
  height = 26.5,
  dpi = 340
)

manifest <- data.table(
  output = c(
    "Figure4E PNG",
    "Figure4E PDF",
    "FigureS5D PNG",
    "FigureS5D PDF",
    "Combined Figure4 PNG",
    "Combined Figure4 PDF",
    "Combined FigureS5 PNG",
    "Combined FigureS5 PDF",
    "Objective ranking table",
    "Figure4E gene list",
    "FigureS5D gene list"
  ),
  path = c(
    FIG4E_PNG,
    FIG4E_PDF,
    S5D_PNG,
    S5D_PDF,
    FIG4_COMBINED_PNG,
    FIG4_COMBINED_PDF,
    S5_COMBINED_PNG,
    S5_COMBINED_PDF,
    file.path(OUT_TAB, "gene_objective_ranking_all_models.tsv"),
    file.path(OUT_TAB, "Figure4E_targetfirst_top10_gene_list.tsv"),
    file.path(OUT_TAB, "FigureS5D_top20_gene_list.tsv")
  )
)

fwrite(
  manifest,
  file.path(OUT_DIR, "Figure4E_S5D_top10_top20_manifest.tsv"),
  sep = "\t"
)

capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

cat("\nDONE.\n")
cat("Figure 4E genes:\n")
cat(paste(fig4e_genes, collapse = ", "), "\n\n")
cat("Figure S5D genes:\n")
cat(paste(figS5d_genes, collapse = ", "), "\n\n")
cat("Output directory:\n", OUT_DIR, "\n")

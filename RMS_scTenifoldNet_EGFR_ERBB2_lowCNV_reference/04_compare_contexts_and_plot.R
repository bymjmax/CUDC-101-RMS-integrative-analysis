#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
options(bitmapType = "cairo")

required <- c("data.table", "ggplot2", "scales")
missing <- required[
  !vapply(required, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing) > 0) {
  stop("Missing R packages: ", paste(missing, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

read_fread_portable <- function(path) {
  if (!file.exists(path)) {
    stop("Input table not found:\n", path)
  }

  if (grepl("\\.gz$", path, ignore.case = TRUE)) {
    gzip_bin <- Sys.which("gzip")

    if (!nzchar(gzip_bin)) {
      stop(
        "gzip executable was not found; ",
        "cannot read compressed table:\n",
        path
      )
    }

    return(
      fread(
        cmd = paste(
          shQuote(gzip_bin),
          "-dc",
          shQuote(path)
        ),
        showProgress = TRUE
      )
    )
  }

  fread(path, showProgress = TRUE)
}

PROJECT_ROOT <- Sys.getenv(
  "PROJECT_ROOT",
  unset = "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260714 scTenifoldKnk_control"
)
RESULT_DIR <- Sys.getenv("RESULT_DIR", unset = file.path(PROJECT_ROOT, "result"))

PERT_DIR <- file.path(RESULT_DIR, "03_context_perturbations")
OUT_DIR <- file.path(RESULT_DIR, "04_context_comparison")
TAB_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR <- file.path(OUT_DIR, "figures")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

read_context <- function(context) {
  tab_dir <- file.path(PERT_DIR, context, "tables")
  primary <- read_fread_portable(
    file.path(
      tab_dir,
      "primary_replicate_gene_wise_results.tsv.gz"
    )
  )
  stability <- read_fread_portable(
    file.path(
      tab_dir,
      "replicate_stability_summary.tsv.gz"
    )
  )
  list(primary = primary, stability = stability)
}

control <- read_context("normal_muscle_control")
malignant <- read_context("malignant_matched")

# -------------------------------------------------------------------------
# Robust context comparison
#
# The context comparison is based on the median perturbation Z across the
# three independent replicates, rather than on replicate 1 alone.
#
# Stable response:
#   strict_support_fraction >= 2/3
#
# This avoids using one stochastic network realization as the primary basis
# for malignant-versus-reference classification.
# -------------------------------------------------------------------------

mal_stab <- malignant$stability[, .(
  gene,
  perturbation,
  perturbation_type,
  targets,
  malignant_Z = median_Z,
  malignant_IQR_Z = IQR_Z,
  malignant_distance = median_distance,
  malignant_FDR = median_FDR,
  malignant_support = strict_support_fraction,
  malignant_FDR_support = FDR_support_fraction
)]

ctrl_stab <- control$stability[, .(
  gene,
  perturbation,
  control_Z = median_Z,
  control_IQR_Z = IQR_Z,
  control_distance = median_distance,
  control_FDR = median_FDR,
  control_support = strict_support_fraction,
  control_FDR_support = FDR_support_fraction
)]

comparison <- merge(
  mal_stab,
  ctrl_stab,
  by = c("gene", "perturbation"),
  all = FALSE
)

# Retain replicate-1 estimates for traceability only.
mal_primary <- malignant$primary[, .(
  gene,
  perturbation,
  malignant_primary_Z = Z,
  malignant_primary_FDR = p.adj,
  malignant_primary_strict = significant_strict
)]

ctrl_primary <- control$primary[, .(
  gene,
  perturbation,
  control_primary_Z = Z,
  control_primary_FDR = p.adj,
  control_primary_strict = significant_strict
)]

comparison <- merge(
  comparison,
  merge(
    mal_primary,
    ctrl_primary,
    by = c("gene", "perturbation"),
    all = TRUE
  ),
  by = c("gene", "perturbation"),
  all.x = TRUE
)

comparison[, delta_Z := malignant_Z - control_Z]
comparison[, log2_distance_ratio := log2(
  (malignant_distance + 1e-12) /
    (control_distance + 1e-12)
)]

comparison[, malignant_stable :=
  malignant_support >= 2 / 3
]

comparison[, control_stable :=
  control_support >= 2 / 3
]

comparison[, response_category := fifelse(
  malignant_stable & !control_stable,
  "Malignant-specific",
  fifelse(
    malignant_stable & control_stable,
    "Shared",
    fifelse(
      !malignant_stable & control_stable,
      "Reference-specific",
      "Neither"
    )
  )
)]

comparison[, stable_malignant_specific :=
  response_category == "Malignant-specific"
]

setorder(comparison, perturbation, -stable_malignant_specific, -delta_Z)
fwrite(
  comparison,
  file.path(TAB_DIR, "malignant_vs_internal_control_gene_wise_comparison.tsv.gz"),
  sep = "\t"
)

category_summary <- comparison[, .N, by = .(perturbation, response_category)]
category_summary[, fraction := N / sum(N), by = perturbation]
fwrite(category_summary, file.path(TAB_DIR, "response_category_summary.tsv"), sep = "\t")

cor_summary <- comparison[, {
  complete <- is.finite(malignant_Z) & is.finite(control_Z)
  rho <- if (sum(complete) >= 10) {
    suppressWarnings(cor(malignant_Z[complete], control_Z[complete], method = "spearman"))
  } else {
    NA_real_
  }
  .(
    n_genes = sum(complete),
    spearman_rho = rho,
    n_malignant_specific = sum(response_category == "Malignant-specific"),
    n_shared = sum(response_category == "Shared"),
    n_reference_specific = sum(response_category == "Reference-specific"),
    n_stable_malignant_specific = sum(stable_malignant_specific)
  )
}, by = perturbation]

fwrite(cor_summary, file.path(TAB_DIR, "context_correlation_summary.tsv"), sep = "\t")

top_specific <- comparison[
  stable_malignant_specific == TRUE
][
  order(perturbation, -delta_Z, malignant_FDR)
][
  ,
  head(.SD, 30),
  by = perturbation
]

fwrite(
  top_specific,
  file.path(TAB_DIR, "top_stable_malignant_specific_genes.tsv"),
  sep = "\t"
)

perturbation_order <- c(
  "EGFR_single_KO",
  "ERBB2_single_KO",
  "EGFR_ERBB2_double_KO",
  "EGFR_single_OE",
  "ERBB2_single_OE",
  "EGFR_ERBB2_double_OE"
)

perturbation_labels <- c(
  "EGFR_single_KO" = "EGFR KO",
  "ERBB2_single_KO" = "ERBB2 KO",
  "EGFR_ERBB2_double_KO" = "EGFR+ERBB2 KO",
  "EGFR_single_OE" = "EGFR OE",
  "ERBB2_single_OE" = "ERBB2 OE",
  "EGFR_ERBB2_double_OE" = "EGFR+ERBB2 OE"
)

comparison[, perturbation_f := factor(
  perturbation,
  levels = perturbation_order,
  labels = perturbation_labels[perturbation_order]
)]

# Label the strongest context-divergent genes in each panel.
label_dt <- comparison[
  order(perturbation, -abs(delta_Z))
][
  ,
  head(.SD, 8),
  by = perturbation
]

p_scatter <- ggplot(
  comparison,
  aes(x = control_Z, y = malignant_Z)
) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(
    aes(colour = response_category),
    size = 1.25,
    alpha = 0.62
  ) +
  facet_wrap(~ perturbation_f, scales = "free", ncol = 3) +
  scale_colour_manual(
    values = c(
      "Malignant-specific" = "#B2182B",
      "Shared" = "#6A3D9A",
      "Reference-specific" = "#2166AC",
      "Neither" = "grey75"
    )
  ) +
  theme_classic(base_size = 11) +
  labs(
    title = "Context dependence of EGFR/ERBB2 virtual perturbation",
    subtitle = "Matched malignant nuclei versus a Step04R2-defined low-CNV internal reference",
    x = "Low-CNV-reference median perturbation Z",
    y = "Matched-malignant median perturbation Z",
    colour = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    legend.position = "bottom"
  )

if (requireNamespace("ggrepel", quietly = TRUE)) {
  p_scatter <- p_scatter +
    ggrepel::geom_text_repel(
      data = label_dt,
      aes(label = gene),
      size = 2.5,
      colour = "black",
      max.overlaps = Inf,
      box.padding = 0.25,
      point.padding = 0.15
    )
}

ggsave(
  file.path(FIG_DIR, "context_Z_scatter.png"),
  p_scatter,
  width = 11.5,
  height = 7.3,
  dpi = 450
)
ggsave(
  file.path(FIG_DIR, "context_Z_scatter.pdf"),
  p_scatter,
  width = 11.5,
  height = 7.3
)

category_summary[, perturbation_f := factor(
  perturbation,
  levels = perturbation_order,
  labels = perturbation_labels[perturbation_order]
)]

p_category <- ggplot(
  category_summary,
  aes(x = perturbation_f, y = N, fill = response_category)
) +
  geom_col(width = 0.78) +
  scale_fill_manual(
    values = c(
      "Malignant-specific" = "#B2182B",
      "Shared" = "#6A3D9A",
      "Reference-specific" = "#2166AC",
      "Neither" = "grey80"
    )
  ) +
  theme_classic(base_size = 11) +
  labs(
    title = "Distribution of context-specific network responses",
    x = NULL,
    y = "Number of genes",
    fill = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 40, hjust = 1, colour = "black"),
    axis.text.y = element_text(colour = "black"),
    legend.position = "bottom"
  )

ggsave(
  file.path(FIG_DIR, "response_category_barplot.png"),
  p_category,
  width = 8.4,
  height = 5.2,
  dpi = 450
)
ggsave(
  file.path(FIG_DIR, "response_category_barplot.pdf"),
  p_category,
  width = 8.4,
  height = 5.2
)

# Heatmap of the strongest stable malignant-specific genes.
heat_genes <- unique(top_specific$gene)
if (length(heat_genes) > 0) {
  heat_dt <- comparison[gene %in% heat_genes, .(
    gene,
    perturbation_f,
    delta_Z,
    stable_malignant_specific
  )]

  gene_order <- comparison[
    gene %in% heat_genes,
    .(max_delta = max(delta_Z, na.rm = TRUE)),
    by = gene
  ][order(max_delta), gene]

  heat_dt[, gene_f := factor(gene, levels = gene_order)]

  p_heat <- ggplot(
    heat_dt,
    aes(x = perturbation_f, y = gene_f, fill = delta_Z)
  ) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      name = expression(Delta * Z)
    ) +
    theme_classic(base_size = 10) +
    labs(
      title = "Stable malignant-specific perturbation responses",
      x = NULL,
      y = NULL
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text.x = element_text(angle = 40, hjust = 1, colour = "black"),
      axis.text.y = element_text(face = "italic", colour = "black")
    )

  ggsave(
    file.path(FIG_DIR, "stable_malignant_specific_deltaZ_heatmap.png"),
    p_heat,
    width = 8.8,
    height = max(5.5, 0.19 * length(gene_order) + 2.5),
    dpi = 450,
    limitsize = FALSE
  )
  ggsave(
    file.path(FIG_DIR, "stable_malignant_specific_deltaZ_heatmap.pdf"),
    p_heat,
    width = 8.8,
    height = max(5.5, 0.19 * length(gene_order) + 2.5),
    limitsize = FALSE
  )
}

# A priori pathway gene sets relevant to the RMS EGFR/ERBB2 mechanism.
pathway_sets <- list(
  EGFR_ERBB_RTK = c(
    "EGFR", "ERBB2", "ERBB3", "GRB2", "SHC1", "SOS1",
    "KRAS", "NRAS", "HRAS", "RAF1"
  ),
  PI3K_AKT_MTOR = c(
    "PIK3CA", "PIK3CB", "PIK3R1", "AKT1", "AKT2", "MTOR",
    "RPTOR", "PTEN", "TSC1", "TSC2", "RHEB"
  ),
  MAPK_ERK = c(
    "KRAS", "NRAS", "HRAS", "RAF1", "BRAF", "MAP2K1",
    "MAP2K2", "MAPK1", "MAPK3", "DUSP6", "ELK1", "FOS"
  ),
  Cell_cycle_E2F_G2M = c(
    "E2F1", "E2F2", "E2F3", "CCNA2", "CCNB1", "CCNB2",
    "CDK1", "CDK2", "MKI67", "TOP2A"
  ),
  Apoptosis_p53 = c(
    "TP53", "BAX", "BAK1", "BCL2", "BCL2L1", "CASP3",
    "CASP8", "CASP9", "PMAIP1", "CDKN1A"
  ),
  Myogenesis = c(
    "MYOD1", "MYOG", "MYF5", "PAX7", "MEF2C", "DES",
    "MYH3", "MYH8", "TNNT2", "NEB"
  ),
  Mesoderm_EMT_ECM = c(
    "VIM", "SNAI1", "SNAI2", "ZEB1", "ZEB2", "TWIST1",
    "FN1", "COL1A1", "COL1A2", "COL3A1"
  )
)

pathway_summary <- rbindlist(lapply(
  names(pathway_sets),
  function(pathway_name) {
    genes <- pathway_sets[[pathway_name]]
    x <- comparison[gene %in% genes]

    if (nrow(x) == 0) return(NULL)

    x[, .(
      pathway = pathway_name,
      n_genes_present = uniqueN(gene),
      mean_malignant_Z = mean(malignant_Z, na.rm = TRUE),
      mean_control_Z = mean(control_Z, na.rm = TRUE),
      mean_delta_Z = mean(delta_Z, na.rm = TRUE),
      median_delta_Z = median(delta_Z, na.rm = TRUE)
    ), by = perturbation]
  }
), fill = TRUE)

if (nrow(pathway_summary) > 0) {
  fwrite(
    pathway_summary,
    file.path(TAB_DIR, "a_priori_pathway_context_summary.tsv"),
    sep = "\t"
  )

  pathway_summary[, perturbation_f := factor(
    perturbation,
    levels = perturbation_order,
    labels = perturbation_labels[perturbation_order]
  )]
  pathway_summary[, pathway_f := factor(
    pathway,
    levels = rev(names(pathway_sets))
  )]

  p_pathway <- ggplot(
    pathway_summary,
    aes(x = perturbation_f, y = pathway_f, fill = mean_delta_Z)
  ) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = n_genes_present), size = 2.7) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      name = "Mean delta Z"
    ) +
    theme_classic(base_size = 10.5) +
    labs(
      title = "Context difference in predefined RMS-relevant pathways",
      subtitle = "Numbers indicate genes from each pathway present in the common network",
      x = NULL,
      y = NULL
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 40, hjust = 1, colour = "black"),
      axis.text.y = element_text(colour = "black")
    )

  ggsave(
    file.path(FIG_DIR, "a_priori_pathway_deltaZ_heatmap.png"),
    p_pathway,
    width = 9.2,
    height = 5.8,
    dpi = 450
  )
  ggsave(
    file.path(FIG_DIR, "a_priori_pathway_deltaZ_heatmap.pdf"),
    p_pathway,
    width = 9.2,
    height = 5.8
  )
}

comparison_method <- data.table(
  item = c(
    "effect_estimate",
    "stable_response_threshold",
    "malignant_specific_definition",
    "shared_definition",
    "reference_specific_definition",
    "reference_label",
    "healthy_donor_reference",
    "primary_replicate_role"
  ),
  value = c(
    "median perturbation Z across 3 independent replicates",
    "strict_support_fraction >= 2/3",
    "malignant support >= 2/3 and reference support < 2/3",
    "malignant support >= 2/3 and reference support >= 2/3",
    "malignant support < 2/3 and reference support >= 2/3",
    "Step04R2-defined low-CNV internal reference",
    "FALSE",
    "retained for traceability only; not used for stable classification"
  )
)

fwrite(
  comparison_method,
  file.path(TAB_DIR, "context_comparison_method.tsv"),
  sep = "\t"
)

report_lines <- c(
  "RMS EGFR/ERBB2 virtual perturbation: low-CNV-reference sensitivity analysis",
  "",
  "Primary interpretation:",
  "- Existing all-malignant Figure 4 remains the main mechanistic analysis.",
  "- The current analysis reruns a sample- and cell-number-matched malignant subset",
  "  together with a Step04R2-defined low-CNV internal reference subset.",
  "- This reference originates from RMS tumour samples and is not healthy-donor normal muscle.",
  "- KO and OE are evaluated within each context relative to that context's own WT GRN.",
  "- Malignant-versus-control delta Z is a context-sensitivity metric, not a direct",
  "  statistical test of expression direction or a clinical treatment effect.",
  "",
  "Stability rule:",
  "- Context classification is based on replicate support rather than replicate 1 alone.",
  "- A stable malignant-specific response requires malignant support >= 2/3",
  "  and low-CNV-reference support < 2/3.",
  "",
  paste0("Compared genes: ", nrow(comparison)),
  paste0("Perturbations: ", uniqueN(comparison$perturbation))
)
writeLines(report_lines, file.path(OUT_DIR, "interpretation_and_limitations.txt"))

capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

cat("Context comparison completed.\n")
cat("Output:", OUT_DIR, "\n")

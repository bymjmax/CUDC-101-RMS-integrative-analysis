# RMS bulk transcriptomics: publication workflow configuration.
# Paths are relative to the repository root; absolute Windows/Linux paths work.
# Edit this file, then: Rscript run_pipeline.R --config config/config.R

config <- list(
  project = "RMS bulk ARMS vs ERMS",
  seed = 1234L,
  output_dir = "results",
  # Each invocation writes a fresh run directory, preserving earlier results.
  run_label = "manuscript",
  modules = c("de", "heatmap", "go", "kegg", "gsea"),

  input = list(
    # Default: reuse the full, precomputed table that produced the 432 DEGs.
    # 'limma' explicitly refits real log-expression data; it is a separate run.
    mode = "precomputed",
    rdata_file = "data/input/analysis.par.rdata",
    analysis_object = "analysis.par",
    contrast = "ARMS.VS.ERMS",
    # If this is set, use the supplied ALL-GENE CSV/TSV instead of RData.
    de_table_file = NULL,
    gene_column = NULL,
    duplicate_symbol_policy = "error", # or 'best_p', recorded in the audit
    logfc_direction = "ARMS_minus_ERMS", # or 'ERMS_minus_ARMS', explicitly flipped
    upstream_method = "Not established by the uploaded downstream scripts",
    dataset_release = "Specify the source/release of the original DE input",

    # NULL uses analysis.par$exp. No artificial expression data are generated.
    expression_file = NULL,
    rdata_expression_path = c("exp"),
    expression_orientation = "auto", # or genes_by_samples / samples_by_genes
    expression_gene_column = NULL,    # default first column in gene-row tables
    expression_sample_column = "sample_id",
    expression_metadata_columns = c(
      "V1", "SequencingID", "ModelID", "IsDefaultEntryForModel",
      "ModelConditionID", "IsDefaultEntryForMC"
    ),
    # DepMap files can contain multiple sequencing records per model.
    default_model_entries_only = TRUE,
    # Supported: log2_tpm_plus1 (no transformation), tpm (log2(TPM+1)).
    # Counts require their own upstream count-analysis workflow.
    expression_scale = "log2_tpm_plus1",
    duplicate_expression_genes = "error", # or 'mean' on the stated log scale
    sample_metadata_file = "data/input/sample_metadata.tsv",
    metadata_sample_column = "sample_id",
    metadata_subtype_column = "subtype",
    metadata_label_column = "display_name",
    metadata_sheet = 1,
    # Do not mix a later release/cohort with the original DE heatmap unnoticed.
    heatmap_cohort_relation = "same_as_DE", # or 'external_visualization'
    expression_dataset_release = "Specify the matched expression source/release"
  ),

  de = list(
    p_cutoff = 0.01,             # RAW P; always a strict '<'
    abs_logfc_cutoff = 1,        # always a strict '>'
    expected_n = 432L,
    count_action = "stop",      # 'stop' or 'warn'; never manufacture 432 rows
    fdr_sensitivity_cutoff = 0.05,
    # Only used when input$mode == 'limma'. These are not claimed as the
    # unobserved settings used to create the historic analysis.par object.
    limma_trend = TRUE,
    limma_robust = FALSE,
    limma_covariates = character(), # e.g. c('batch'); must exist in metadata
    minimum_group_n = 2L
  ),

  heatmap = list(
    n = 50L,
    # Latest uploaded real-sample TOP50 script ranks by absolute log2FC.
    # 'pvalue' reproduces the alternative historical significance ranking.
    rank_by = "abs_logfc",
    # 'strict': the selected 50 must be present; 'available': explicitly select
    # the highest-ranked DEGs measurable in this expression matrix.
    selection = "strict",
    cluster_rows = TRUE,
    cluster_within_subtype = TRUE,
    z_limit = 2,
    show_sample_names = TRUE,
    width = 12,
    height = 14,
    font_size = 12,
    gene_font_size = 10,
    sample_font_size = 9
  ),

  enrichment = list(
    reference_dir = "data/reference",
    allow_kegg_download = TRUE, # cached KEGG references support offline reruns
    # Defaults preserve exact SYMBOL mapping used in the original bitr calls.
    # Enable ALIAS only explicitly; mapping changes are exported.
    allow_symbol_alias = FALSE,
    ora_groups = c("All_DEGs", "ARMS_high", "ERMS_high"),
    go_ontologies = c("BP", "CC", "MF"),
    ora_p_cutoff = 0.05,
    ora_fdr_cutoff = 0.05,
    ora_q_cutoff = 0.2,
    ora_min_size = 10L,
    ora_max_size = 500L,
    # Historical reference counts are expectations, not forced mapping sizes.
    expected_deg_entrez = 377L,
    expected_background_entrez = 29051L,
    gsea_collections = c("GO_BP", "KEGG"),
    gsea_rank_statistic = "logFC", # or 't' when that statistic is available
    gsea_min_size = 10L,
    gsea_max_size = 500L,
    gsea_fdr_cutoff = 0.25,
    gsea_method = "multilevel",   # or 'simple' for the legacy 1000-permutation run
    gsea_simple_permutations = 1000L,
    gsea_weight = 1,
    top_terms = 10L,
    gsea_curve_n_per_direction = 2L
  ),

  plots = list(
    family = "sans",
    base_size = 14,
    title_size = 18,
    subtitle_size = 14,
    axis_text_size = 12,
    border_mm = 0.27,
    dpi = 320L,
    width = 13,
    height = 8.5,
    arms = "#E41A1C",
    erms = "#377EB8",
    nonsignificant = "#999999",
    light_red = "#E88B8B",
    light_blue = "#6FA8DC",
    labels = c(
      "ERVW.1", "ASS1", "CTGF", "LY6E", "PIPOX", "FGF8", "GJA1",
      "SORCS1", "IGLJ2", "PRDM12", "FUOM", "PGM5", "NOS1", "FITM1", "SLIT2"
    )
  )
)

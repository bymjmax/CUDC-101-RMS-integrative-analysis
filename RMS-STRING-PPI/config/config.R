# All paths are relative to the repository root. Use real tables, not these
# header-only templates. No data or software version is invented here.
config <- list(
  project = "RMS_ARMS_vs_ERMS_STRING", seed = 1234L,
  output_dir = "results",
  input = list(
    deg_file = "data/DEGs_432.csv", deg_mode = "DEG_table",
    # DEG_table: every row must pass the strict thresholds. all_gene_table:
    # filter a full differential table using raw P, never adjusted P.
    logfc_direction = "ARMS_minus_ERMS",
    edges_file = "data/string_interactions.tsv",
    # Optional canonical map: node,gene_symbol,preferred_name. Essential when
    # edge endpoints are STRING IDs and preferred-name columns are absent.
    node_map_file = NULL,
    edge_source_column = NULL, edge_target_column = NULL,
    score_column = NULL,
    # 1 or 1000 overrides inference. auto rejects ambiguous all-0/1 scores.
    score_scale = "auto"
  ),
  de = list(raw_p_cutoff = 0.01, abs_logfc_cutoff = 1, expected_genes = 432L),
  network = list(
    min_confidence = 0.4, expected_nodes = 372L,
    # A choice in THIS implementation; the historical setting is unverified.
    isolate_policy = "connected_only", allow_non_DEG_nodes = FALSE
  ),
  ranking = list(
    # compute: maximal-clique MCC on the entire cleaned graph.
    # import: full cytoHubba export, with score and (optional) unique rank.
    mcc_source = "compute", mcc_file = NULL,
    mcc_node_column = NULL, mcc_score_column = NULL, mcc_rank_column = NULL,
    compute_mcc_crosscheck = TRUE,
    top_n = 8L, boundary_ties = "stop",
    # Historical membership is a CHECK, never a source of calculated scores.
    expected_hub_symbols = c("CDH2", "CCN2", "FGF8", "ERBB2", "SPP1", "PTEN", "FGFR2", "RUNX2")
  ),
  layers = list(
    # rank_count is a NEW reproducible visual reconstruction, not proof of the
    # undocumented original BC thresholds. Use import for original membership.
    mode = "rank_count", file = NULL, inner_n = 34L, inner_middle_n = 102L
  ),
  enrichment = list(
    reference_dir = "data/references", mapping_file = NULL,
    allow_symbol_alias = FALSE, ambiguous_mapping = "error",
    allow_kegg_download = TRUE,
    collections = c("GO_BP", "GO_MF", "KEGG"),
    raw_p_cutoff = 0.2, bh_cutoff = 0.2, q_cutoff = 0.2,
    min_size = 2L, max_size = 500L, top_n = 5L
  ),
  plots = list(base_size = 12, family = "sans", dpi = 600L),
  # Provenance of the historical export. NA means not recorded, not current.
  provenance = list(
    string_version = NA_character_, export_date = NA_character_,
    species_taxid = 9606L, species_evidence = "human study / new-code setting; export not available",
    network_type = NA_character_, network_flavor = NA_character_,
    additional_interactors = NA_integer_,
    historical_isolate_policy = NA_character_,
    cytoscape_version = NA_character_, cytohubba_version = NA_character_
  ),
  # Used only by the explicit optional API-download script. Fill the actual
  # chosen version and type; this is a new reanalysis, not the historical file.
  api = list(version = NA_character_, network_type = NA_character_,
             species_taxid = 9606L, add_nodes = 0L,
             caller_identity = "RMS-STRING-PPI")
)

map_hub_background <- function(background, hubs, cfg, root, outdir) {
  background <- sort(unique(trimws(as.character(background))), method = "radix")
  hubs <- unique(trimws(as.character(hubs)))
  if (anyNA(background) || any(!nzchar(background)) || !all(hubs %in% background)) abort("Hub symbols must belong to the declared background symbol set.")
  if (!is.null(cfg$enrichment$mapping_file)) {
    df <- read_table(resolve_path(cfg$enrichment$mapping_file, root))
    symbol <- find_column(df, c("gene_symbol", "SYMBOL", "query"))
    entrez <- find_column(df, "ENTREZID")
    mapping <- unique(data.frame(query = trimws(as.character(df[[symbol]])),
                   SYMBOL = trimws(as.character(df[[symbol]])), ENTREZID = trimws(as.character(df[[entrez]])),
                   mapping_source = "reviewed_input_mapping"))
    mapping <- mapping[mapping$query %in% background, , drop = FALSE]
    metadata <- list(type = "reviewed_input_mapping", file = cfg$enrichment$mapping_file)
  } else {
    ref <- get_symbol_reference(cfg, root)
    mapping <- ref$mapping[ref$mapping$query %in% background, , drop = FALSE]
    mapping$mapping_source <- "SYMBOL"
    missing <- setdiff(background, mapping$query)
    if (cfg$enrichment$allow_symbol_alias && length(missing)) {
      alias_ref <- get_symbol_reference(cfg, root, alias = TRUE)
      if (!identical(ref$metadata$package_versions[["org.Hs.eg.db"]], alias_ref$metadata$package_versions[["org.Hs.eg.db"]])) abort("SYMBOL and ALIAS annotation snapshots differ.")
      aliases <- alias_ref$mapping[alias_ref$mapping$query %in% missing, , drop = FALSE]
      aliases$mapping_source <- "ALIAS"
      mapping <- rbind(mapping, aliases)
    }
    metadata <- ref$metadata
  }
  mapping <- unique(mapping)
  if (anyNA(mapping$ENTREZID) || any(!grepl("^[0-9]+$", mapping$ENTREZID))) abort("Annotation mapping must contain real numeric Entrez identifiers.")
  mapping <- mapping[order(mapping$query, mapping$ENTREZID, method = "radix"), , drop = FALSE]
  counts <- vapply(split(mapping$ENTREZID, mapping$query), function(ids) length(unique(ids)), integer(1))
  ambiguous <- names(counts[counts > 1L])
  write_table(mapping, file.path(outdir, "background_SYMBOL_ENTREZ_mapping.tsv"))
  write_table(mapping[mapping$query %in% ambiguous, , drop = FALSE], file.path(outdir, "ambiguous_annotation_mappings.tsv"))
  write_table(data.frame(gene_symbol = setdiff(background, mapping$query)), file.path(outdir, "unmapped_background_symbols.tsv"))
  write_table(data.frame(gene_symbol = background), file.path(outdir, "ORA_input_background_symbols.tsv"))
  if (length(ambiguous) && cfg$enrichment$ambiguous_mapping == "error") abort("One-to-many Entrez mappings found. Review the exported mappings or explicitly choose expand; no first-hit selection is hidden.")
  hubmap <- mapping[mapping$query %in% hubs, , drop = FALSE]
  write_table(hubmap, file.path(outdir, "hub_SYMBOL_ENTREZ_mapping.tsv"))
  if (!all(hubs %in% hubmap$query)) abort("At least one hub failed annotation mapping. Review the actual OrgDb snapshot and any aliases.")
  query <- sort(unique(hubmap$ENTREZID), method = "radix")
  universe <- sort(unique(mapping$ENTREZID), method = "radix")
  if (!length(universe) || !all(query %in% universe)) abort("Empty or incompatible Entrez universe.")
  write_table(data.frame(metric = c("background_symbols", "mapped_background_symbols", "background_ENTREZ", "hub_symbols", "mapped_hub_symbols", "hub_ENTREZ", "ambiguous_symbols"),
    value = c(length(background), length(unique(mapping$query)), length(universe), length(hubs), length(unique(hubmap$query)), length(query), length(ambiguous))), file.path(outdir, "ORA_mapping_counts.tsv"))
  saveRDS(metadata, file.path(outdir, "mapping_provenance.rds"))
  list(query = query, universe = universe, mapping = mapping, metadata = metadata)
}

empty_ora <- function() data.frame(ID = character(), Description = character(), GeneRatio = character(),
  BgRatio = character(), pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer())

filter_ora <- function(df, cfg) {
  keep <- is.finite(df$pvalue) & is.finite(df$p.adjust) &
    df$pvalue <= cfg$enrichment$raw_p_cutoff & df$p.adjust <= cfg$enrichment$bh_cutoff
  # clusterProfiler ignores the q-value gate if q-values could not all be
  # estimated. State that fact; never claim a q gate was applied when absent.
  q_applied <- nrow(df) > 0L && all(is.finite(df$qvalue))
  if (q_applied) keep <- keep & df$qvalue <= cfg$enrichment$q_cutoff
  list(retained = df[keep, , drop = FALSE], q_applied = q_applied)
}

run_hub_collection <- function(mapping, reference, collection, cfg, outdir) {
  require_packages("clusterProfiler")
  if (startsWith(collection, "GO_") && !is.null(mapping$metadata$package_versions)) {
    if (!identical(mapping$metadata$package_versions[["org.Hs.eg.db"]], reference$metadata$package_versions[["org.Hs.eg.db"]])) abort("GO and gene-ID mapping use different OrgDb snapshots.")
  }
  term2gene <- reference$term2gene
  effective <- intersect(mapping$universe, unique(as.character(term2gene$gene)))
  query_effective <- intersect(mapping$query, effective)
  # Frozen GOALL/KEGG sets make an enrichment rerun independent of subsequent
  # database updates. enricher is clusterProfiler's generic ORA interface.
  object <- if (length(query_effective)) clusterProfiler::enricher(
    gene = mapping$query, universe = mapping$universe, TERM2GENE = term2gene,
    TERM2NAME = reference$term2name, pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
    minGSSize = cfg$enrichment$min_size, maxGSSize = cfg$enrichment$max_size
  ) else NULL
  df <- if (is.null(object)) empty_ora() else as.data.frame(object@result)
  if (!nrow(df)) df <- empty_ora()
  df <- df[order(df$p.adjust, df$pvalue, df$ID, method = "radix"), , drop = FALSE]
  df$Category <- rep(collection, nrow(df))
  df$geneID_ENTREZ <- df$geneID
  lookup <- split(mapping$mapping$query, mapping$mapping$ENTREZID)
  df$geneID_SYMBOL <- vapply(strsplit(df$geneID, "/", fixed = TRUE), function(ids)
    paste(unique(unlist(lookup[ids], use.names = FALSE)), collapse = "/"), character(1))
  df$GeneRatio_num <- ratio_numeric(df$GeneRatio)
  filtered <- filter_ora(df, cfg)
  retained <- filtered$retained
  stringent <- df[is.finite(df$p.adjust) & df$p.adjust < 0.05, , drop = FALSE]
  stem <- paste0(collection, "_Hub8")
  write_csv(df, file.path(outdir, paste0(stem, "_all_tests.csv")))
  write_csv(retained, file.path(outdir, paste0(stem, "_retained_exploratory.csv")))
  write_csv(stringent, file.path(outdir, paste0(stem, "_BH_lt0.05.csv")))
  write_table(data.frame(ENTREZID = mapping$query), file.path(outdir, paste0(stem, "_query_ENTREZ.tsv")))
  write_table(data.frame(ENTREZID = effective), file.path(outdir, paste0(stem, "_effective_universe_ENTREZ.tsv")))
  summary <- data.frame(collection = collection, query_ENTREZ = length(mapping$query),
    annotated_query_ENTREZ = length(query_effective), input_universe_ENTREZ = length(mapping$universe),
    effective_universe_ENTREZ = length(effective), tested_terms = nrow(df), exploratory_terms = nrow(retained),
    BH_lt0.05_terms = nrow(stringent), qvalue_filter_applied = filtered$q_applied,
    raw_p_cutoff = cfg$enrichment$raw_p_cutoff, BH_cutoff = cfg$enrichment$bh_cutoff, q_cutoff = cfg$enrichment$q_cutoff)
  write_table(summary, file.path(outdir, paste0(stem, "_summary.tsv")))
  saveRDS(list(object = object, all_tests = df, retained = retained, summary = summary,
                reference_metadata = reference$metadata), file.path(outdir, paste0(stem, "_results.rds")))
  list(top = pick_top_terms(retained, cfg$enrichment$top_n), summary = summary)
}

run_hub_enrichment <- function(background, hubs, cfg, root, outdir, background_label) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  mapping <- map_hub_background(background, hubs, cfg, root, outdir)
  summaries <- tops <- list()
  for (collection in cfg$enrichment$collections) {
    reference <- get_collection_reference(collection, cfg, root)
    result <- run_hub_collection(mapping, reference, collection, cfg, outdir)
    summaries[[collection]] <- result$summary
    tops[[collection]] <- result$top
  }
  summary <- do.call(rbind, summaries); top <- do.call(rbind, tops)
  rownames(summary) <- rownames(top) <- NULL
  write_csv(summary, file.path(outdir, "Hub8_ORA_summary.csv"))
  write_csv(top, file.path(outdir, "Hub8_each_category_top5_plotdata.csv"))
  subtitle <- sprintf("%s; exploratory BH <= %.2g, raw P <= %.2g", background_label, cfg$enrichment$bh_cutoff, cfg$enrichment$raw_p_cutoff)
  plot_hub_enrichment(top, cfg, file.path(outdir, "figures"), subtitle)
  invisible(summary)
}

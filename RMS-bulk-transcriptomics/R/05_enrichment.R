# Frozen annotations + one declared background; failures never produce invented
# terms, statistics, or Entrez identifiers.
reference_metadata <- function(type, packages = character(), source = NULL) {
  versions <- if (length(packages)) stats::setNames(vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)), packages) else character()
  list(schema_version = 1L, type = type, created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
        source = source, package_versions = versions)
}

load_reference <- function(file, type) {
  obj <- readRDS(file)
  if (!is.list(obj) || !identical(obj$metadata$schema_version, 1L) || !identical(obj$metadata$type, type)) {
    abort("Reference cache has an incompatible schema: ", file)
  }
  obj
}

get_symbol_reference <- function(cfg, root, alias = FALSE) {
  directory <- resolve_path(cfg$enrichment$reference_dir, root)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  type <- if (alias) "symbol_alias_mapping" else "symbol_mapping"
  file <- file.path(directory, paste0(type, ".rds"))
  if (file.exists(file)) return(load_reference(file, type))
  require_packages(c("org.Hs.eg.db", "AnnotationDbi"))
  db <- org.Hs.eg.db::org.Hs.eg.db
  keytype <- if (alias) "ALIAS" else "SYMBOL"
  keys <- AnnotationDbi::keys(db, keytype = keytype)
  values <- AnnotationDbi::select(db, keys = keys, columns = c("SYMBOL", "ENTREZID"), keytype = keytype)
  values$query <- as.character(values[[keytype]])
  values$SYMBOL <- as.character(values$SYMBOL)
  values$ENTREZID <- as.character(values$ENTREZID)
  values <- unique(values[!is.na(values$ENTREZID) & !is.na(values$query), c("query", "SYMBOL", "ENTREZID")])
  obj <- list(mapping = values, metadata = reference_metadata(type, c("org.Hs.eg.db", "AnnotationDbi")))
  saveRDS(obj, file)
  obj
}

map_de_genes <- function(de, cfg, root, audit_dir) {
  ref <- get_symbol_reference(cfg, root)
  mapping <- ref$mapping[ref$mapping$query %in% de$gene_symbol, , drop = FALSE]
  mapping$mapping_source <- "SYMBOL"
  unmapped <- setdiff(de$gene_symbol, mapping$query)
  if (cfg$enrichment$allow_symbol_alias && length(unmapped)) {
    alias_ref <- get_symbol_reference(cfg, root, alias = TRUE)
    # Do not combine snapshots made from different OrgDb versions.
    if (!identical(ref$metadata$package_versions[["org.Hs.eg.db"]], alias_ref$metadata$package_versions[["org.Hs.eg.db"]])) {
      abort("SYMBOL and ALIAS caches use different org.Hs.eg.db versions; use a consistent reference snapshot.")
    }
    alias <- alias_ref$mapping[alias_ref$mapping$query %in% unmapped, , drop = FALSE]
    alias$mapping_source <- "ALIAS"
    mapping <- rbind(mapping, alias)
  }
  mapping <- unique(mapping)
  mapping <- mapping[order(mapping$query, mapping$ENTREZID, method = "radix"), , drop = FALSE]
  write_table(mapping, file.path(audit_dir, "SYMBOL_to_ENTREZ_mapping.tsv"))
  write_table(data.frame(gene_symbol = setdiff(de$gene_symbol, mapping$query)), file.path(audit_dir, "unmapped_gene_symbols.tsv"))
  mapped <- merge(de, mapping, by.x = "gene_symbol", by.y = "query", all = FALSE, sort = FALSE)
  mapped <- mapped[order(mapped$gene_symbol, mapped$ENTREZID, method = "radix"), , drop = FALSE]
  universe <- sort(unique(mapped$ENTREZID), method = "radix")
  deg <- sort(unique(mapped$ENTREZID[mapped$is_DEG]), method = "radix")
  if (!length(universe)) abort("No tested genes map to Entrez IDs. Verify ID type, spelling and annotation snapshot.")
  counts <- data.frame(
    metric = c("input_tested_symbols", "input_DEG_symbols", "mapped_tested_symbols", "mapped_DEG_symbols",
               "background_unique_ENTREZ", "DEG_unique_ENTREZ", "expected_DEG_ENTREZ", "expected_background_ENTREZ"),
    value = c(nrow(de), sum(de$is_DEG), length(unique(mapped$gene_symbol)), length(unique(mapped$gene_symbol[mapped$is_DEG])),
              length(universe), length(deg), cfg$enrichment$expected_deg_entrez %||% NA,
              cfg$enrichment$expected_background_entrez %||% NA)
  )
  write_table(counts, file.path(audit_dir, "mapping_summary.tsv"))
  write_table(data.frame(ENTREZID = universe), file.path(audit_dir, "ORA_input_background_ENTREZ.tsv"))
  for (pair in list(c("DEG", length(deg), cfg$enrichment$expected_deg_entrez),
                    c("background", length(universe), cfg$enrichment$expected_background_entrez))) {
    if (length(pair) == 3 && !is.na(pair[3]) && as.numeric(pair[2]) != as.numeric(pair[3])) {
      warning(pair[1], " Entrez count = ", pair[2], "; historical expectation = ", pair[3],
              ". Record the annotation version; counts are not forced.", call. = FALSE)
    }
  }
  list(mapped = mapped, universe = universe, mapping = mapping, metadata = ref$metadata)
}

get_go_reference <- function(cfg, root) {
  file <- file.path(resolve_path(cfg$enrichment$reference_dir, root), "GO_annotations.rds")
  if (file.exists(file)) return(load_reference(file, "GO_annotations"))
  require_packages(c("org.Hs.eg.db", "GO.db", "AnnotationDbi"))
  db <- org.Hs.eg.db::org.Hs.eg.db
  records <- AnnotationDbi::select(db, keys = AnnotationDbi::keys(db, keytype = "ENTREZID"),
                                   keytype = "ENTREZID", columns = c("GOALL", "ONTOLOGYALL"))
  records <- unique(data.frame(gene = as.character(records$ENTREZID),
                                term = as.character(records$GOALL),
                                ontology = as.character(records$ONTOLOGYALL)))
  records <- records[!is.na(records$term) & !is.na(records$ontology), , drop = FALSE]
  term_ids <- unique(records$term)
  known <- intersect(term_ids, AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID"))
  term_names <- AnnotationDbi::select(GO.db::GO.db, keys = known, keytype = "GOID", columns = "TERM")
  names(term_names) <- c("term", "name")
  obj <- list(
    sets = stats::setNames(lapply(c("BP", "CC", "MF"), function(ontology) {
      list(term2gene = unique(records[records$ontology == ontology, c("term", "gene")]), term2name = term_names)
    }), paste0("GO_", c("BP", "CC", "MF"))),
    metadata = reference_metadata("GO_annotations", c("org.Hs.eg.db", "GO.db", "AnnotationDbi"), "GOALL/ONTOLOGYALL, human OrgDb")
  )
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file)
  obj
}

get_kegg_reference <- function(cfg, root) {
  file <- file.path(resolve_path(cfg$enrichment$reference_dir, root), "KEGG_hsa_annotations.rds")
  if (file.exists(file)) return(load_reference(file, "KEGG_annotations"))
  if (!cfg$enrichment$allow_kegg_download) abort("KEGG snapshot absent and downloads disabled. Supply a previously generated KEGG_hsa_annotations.rds or allow one reference download.")
  require_packages("KEGGREST")
  message("Obtaining human KEGG annotations for a dated local reference snapshot.")
  links <- tryCatch(KEGGREST::keggLink("pathway", "hsa"), error = function(e) abort("KEGG annotation download failed: ", conditionMessage(e), ". No substitute pathways were generated."))
  descriptions <- tryCatch(KEGGREST::keggList("pathway", "hsa"), error = function(e) abort("KEGG pathway-name download failed: ", conditionMessage(e)))
  term2gene <- unique(data.frame(term = sub("^path:", "", unname(links)), gene = sub("^hsa:", "", names(links))))
  term2name <- data.frame(term = sub("^path:", "", names(descriptions)),
                           name = sub(" - Homo sapiens \\(human\\)$", "", unname(descriptions)))
  if (!nrow(term2gene) || !nrow(term2name)) abort("KEGG returned empty annotations.")
  obj <- list(term2gene = term2gene, term2name = term2name,
                metadata = reference_metadata("KEGG_annotations", "KEGGREST", "KEGG REST: link/pathway/hsa; list/pathway/hsa"))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file)
  obj
}

get_collection_reference <- function(collection, cfg, root) {
  if (collection == "KEGG") return(get_kegg_reference(cfg, root))
  ref <- get_go_reference(cfg, root)
  sets <- ref$sets[[collection]]
  if (is.null(sets)) abort("Unknown GO collection: ", collection)
  c(sets, list(metadata = ref$metadata))
}

empty_ora <- function() data.frame(
  ID = character(), Description = character(), GeneRatio = character(), BgRatio = character(),
  pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(), geneID = character(), Count = integer()
)

run_ora <- function(mapping, reference, collection, group, cfg, outdir) {
  require_packages(c("clusterProfiler", "ggplot2"))
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  de <- mapping$mapped
  keep <- switch(group, All_DEGs = de$is_DEG, ARMS_high = de$direction == "ARMS_high", ERMS_high = de$direction == "ERMS_high")
  query <- unique(de$ENTREZID[keep])
  effective_universe <- intersect(mapping$universe, unique(reference$term2gene$gene))
  annotated_query <- intersect(query, effective_universe)
  object <- if (length(annotated_query)) clusterProfiler::enricher(
    gene = query, universe = mapping$universe, TERM2GENE = reference$term2gene,
    TERM2NAME = reference$term2name, pvalueCutoff = 1, qvalueCutoff = 1,
    pAdjustMethod = "BH", minGSSize = cfg$enrichment$ora_min_size,
    maxGSSize = cfg$enrichment$ora_max_size
  ) else NULL
  result <- if (is.null(object)) empty_ora() else as.data.frame(object@result)
  if (!nrow(result)) result <- empty_ora()
  result <- result[order(result$p.adjust, result$pvalue, result$ID), , drop = FALSE]
  significant <- result[is.finite(result$pvalue) & is.finite(result$p.adjust) &
                          result$pvalue < cfg$enrichment$ora_p_cutoff & result$p.adjust < cfg$enrichment$ora_fdr_cutoff, , drop = FALSE]
  qvalue_applied <- nrow(result) > 0 && all(is.finite(result$qvalue))
  if (qvalue_applied) significant <- significant[significant$qvalue < cfg$enrichment$ora_q_cutoff, , drop = FALSE]
  else if (nrow(result)) warning(collection, "/", group, ": q-values unavailable; significance uses raw P and BH-adjusted P cutoffs, recorded in the summary.", call. = FALSE)
  # Save BOTH the full test family and the filtered results. BH is never
  # recalculated after selecting top terms or a pathway of interest.
  stem <- paste0(collection, "_", group)
  write_csv(result, file.path(outdir, paste0(stem, "_all_tests.csv")))
  write_csv(significant, file.path(outdir, paste0(stem, "_significant.csv")))
  write_table(data.frame(ENTREZID = query), file.path(outdir, paste0(stem, "_query_ENTREZ.tsv")))
  write_table(data.frame(ENTREZID = effective_universe), file.path(outdir, paste0(stem, "_effective_universe_ENTREZ.tsv")))
  summary <- data.frame(collection = collection, group = group, query_ENTREZ = length(query),
                        query_annotated_ENTREZ = length(annotated_query), input_universe_ENTREZ = length(mapping$universe),
                        effective_universe_ENTREZ = length(effective_universe), tested_terms = nrow(result),
                        significant_terms = nrow(significant), qvalue_filter_applied = qvalue_applied)
  write_table(summary, file.path(outdir, paste0(stem, "_summary.tsv")))
  saveRDS(list(object = object, all_tests = result, significant = significant, summary = summary,
                reference_metadata = reference$metadata), file.path(outdir, paste0(stem, "_results.rds")))
  plot_ora(significant, collection, group, cfg, file.path(outdir, "figures", stem))
  invisible(summary)
}

build_gsea_ranks <- function(mapping, cfg, outdir) {
  df <- mapping$mapped
  statistic <- cfg$enrichment$gsea_rank_statistic
  df <- df[is.finite(df[[statistic]]), , drop = FALSE]
  if (!nrow(df)) abort("No finite GSEA statistic: ", statistic)
  # Multiple symbols may map to one Entrez ID. Keep the largest absolute
  # ranking statistic, then lowest raw P, then lexical symbol; export choices.
  df <- df[order(-abs(df[[statistic]]), df$P.Value, df$gene_symbol, df$ENTREZID, method = "radix"), , drop = FALSE]
  discarded <- df[duplicated(df$ENTREZID), , drop = FALSE]
  df <- df[!duplicated(df$ENTREZID), , drop = FALSE]
  df <- df[order(-df[[statistic]], df$ENTREZID, method = "radix"), , drop = FALSE]
  ranks <- stats::setNames(df[[statistic]], df$ENTREZID)
  if (length(ranks) < cfg$enrichment$gsea_min_size) abort("Too few all-gene ranks for GSEA.")
  if (all(ranks == 0)) abort("All GSEA ranking statistics are zero.")
  write_table(df, file.path(outdir, "GSEA_all_gene_ranking.tsv"))
  write_table(discarded, file.path(outdir, "GSEA_duplicate_ENTREZ_discarded.tsv"))
  ties <- sum(duplicated(ranks))
  write_table(data.frame(ranked_genes = length(ranks), tied_statistic_entries = ties,
                          tie_fraction = ties / length(ranks), statistic = statistic), file.path(outdir, "GSEA_ranking_summary.tsv"))
  if (ties) warning("GSEA ranks contain exact ties (", signif(100 * ties / length(ranks), 3), "%). Lexical Entrez order is deterministic; statistics are not jittered.", call. = FALSE)
  list(ranks = ranks, representatives = df)
}

run_gsea <- function(ranking, reference, collection, cfg, outdir) {
  require_packages(c("fgsea", "BiocParallel", "ggplot2"))
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  pathways <- lapply(split(as.character(reference$term2gene$gene), reference$term2gene$term), unique)
  overlap <- vapply(pathways, function(g) length(intersect(g, names(ranking$ranks))), integer(1))
  eligible <- overlap >= cfg$enrichment$gsea_min_size & overlap <= cfg$enrichment$gsea_max_size
  if (!any(eligible)) abort("No ", collection, " sets meet the declared size range after overlap with all-gene ranks.")
  args <- list(pathways = pathways, stats = ranking$ranks, minSize = cfg$enrichment$gsea_min_size,
                maxSize = cfg$enrichment$gsea_max_size, gseaParam = cfg$enrichment$gsea_weight,
                scoreType = "std", BPPARAM = BiocParallel::SerialParam())
  set.seed(cfg$seed)
  res <- if (cfg$enrichment$gsea_method == "multilevel") {
    do.call(fgsea::fgseaMultilevel, c(args, list(eps = 0)))
  } else do.call(fgsea::fgseaSimple, c(args, list(nperm = cfg$enrichment$gsea_simple_permutations)))
  res <- as.data.frame(res)
  if (!nrow(res)) abort("GSEA returned no tests for ", collection)
  result <- data.frame(ID = res$pathway,
                        Description = reference$term2name$name[match(res$pathway, reference$term2name$term)],
                        ES = res$ES, NES = res$NES, pvalue = res$pval, p.adjust = res$padj,
                        setSize = res$size,
                        Count = lengths(res$leadingEdge),
                        leadingEdge_ENTREZ = vapply(res$leadingEdge, paste, character(1), collapse = "/"),
                        stringsAsFactors = FALSE)
  lookup <- stats::setNames(ranking$representatives$gene_symbol, ranking$representatives$ENTREZID)
  result$leadingEdge_SYMBOL <- vapply(res$leadingEdge, function(ids) paste(unname(lookup[ids]), collapse = "/"), character(1))
  unknown <- is.na(result$Description) | result$Description == ""
  result$Description[unknown] <- result$ID[unknown]
  result$direction <- ifelse(result$NES > 0, "ARMS_enriched", ifelse(result$NES < 0, "ERMS_enriched", "Zero_or_undefined_NES"))
  result <- result[order(result$p.adjust, -abs(result$NES), result$ID, na.last = TRUE), , drop = FALSE]
  significant <- result[is.finite(result$p.adjust) & result$p.adjust < cfg$enrichment$gsea_fdr_cutoff & is.finite(result$NES), , drop = FALSE]
  write_csv(result, file.path(outdir, paste0("GSEA_", collection, "_all_tests.csv")))
  write_csv(significant, file.path(outdir, paste0("GSEA_", collection, "_FDR_significant.csv")))
  write_table(data.frame(term = names(overlap), overlap_size = overlap, tested_size_range = eligible),
              file.path(outdir, paste0("GSEA_", collection, "_gene_set_overlap.tsv")))
  saveRDS(list(raw_fgsea = res, all_tests = result, significant = significant, ranks = ranking$ranks,
                reference_metadata = reference$metadata), file.path(outdir, paste0("GSEA_", collection, "_results.rds")))
  plot_gsea(result, pathways, ranking$ranks, collection, cfg, file.path(outdir, "figures"))
  invisible(data.frame(collection = collection, ranked_genes = length(ranking$ranks), tested_sets = nrow(result),
                        significant_sets = nrow(significant), FDR_cutoff = cfg$enrichment$gsea_fdr_cutoff))
}

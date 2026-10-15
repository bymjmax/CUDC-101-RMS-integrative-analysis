read_degs <- function(cfg, root, outdir) {
  df <- read_table(resolve_path(cfg$input$deg_file, root))
  symbol <- find_column(df, c("gene_symbol", "SYMBOL", "Gene", "symbol"))
  fc <- find_column(df, c("logFC", "log2FC", "log2FoldChange"))
  p <- find_column(df, c("P.Value", "pvalue", "p_value", "raw_p"))
  df$gene_symbol <- trimws(as.character(df[[symbol]]))
  df$logFC <- numeric_column(df[[fc]], fc)
  df$raw_p <- numeric_column(df[[p]], p)
  if (anyNA(df$gene_symbol) || any(!nzchar(df$gene_symbol))) abort("Empty DEG symbols.")
  if (anyDuplicated(df$gene_symbol)) abort("Duplicated DEG symbols; resolve them in the upstream differential table.")
  if (any(!is.finite(df$logFC)) || any(!is.finite(df$raw_p)) || any(df$raw_p < 0 | df$raw_p > 1)) abort("Invalid logFC or raw P values.")
  if (cfg$input$logfc_direction == "ERMS_minus_ARMS") df$logFC <- -df$logFC
  df$is_DEG <- df$raw_p < cfg$de$raw_p_cutoff & abs(df$logFC) > cfg$de$abs_logfc_cutoff
  df$direction <- ifelse(df$logFC > 0, "ARMS_high", ifelse(df$logFC < 0, "ERMS_high", "unchanged"))
  write_csv(df, file.path(outdir, "DEG_input_audit.csv"))
  if (cfg$input$deg_mode == "DEG_table" && any(!df$is_DEG)) abort("DEG_table contains rows that fail raw P < 0.01 and |log2FC| > 1 (or your declared thresholds).")
  deg <- df[df$is_DEG, , drop = FALSE]
  deg <- deg[order(deg$gene_symbol, method = "radix"), , drop = FALSE]
  write_csv(deg, file.path(outdir, "DEGs_for_STRING.csv"))
  writeLines(deg$gene_symbol, file.path(outdir, "STRING_input_DEGs_gene_symbols.txt"), useBytes = TRUE)
  write_table(data.frame(metric = c("input_rows", "unique_DEGs", "expected_DEGs"),
                          value = c(nrow(df), nrow(deg), cfg$de$expected_genes %||% NA)), file.path(outdir, "DEG_counts.tsv"))
  check_expected(nrow(deg), cfg$de$expected_genes, "Unique DEGs")
  deg
}

read_node_map <- function(file) {
  if (is.null(file)) return(NULL)
  df <- read_table(file)
  node <- find_column(df, c("node", "stringId", "string_id"))
  symbol <- find_column(df, c("gene_symbol", "SYMBOL", "queryItem"))
  preferred <- find_column(df, c("preferred_name", "preferredName"), required = FALSE)
  out <- data.frame(node = trimws(as.character(df[[node]])),
                     gene_symbol = trimws(as.character(df[[symbol]])),
                     preferred_name = if (is.null(preferred)) trimws(as.character(df[[symbol]])) else trimws(as.character(df[[preferred]])))
  if (anyNA(out$node) || anyNA(out$gene_symbol) || any(!nzchar(out$node)) || any(!nzchar(out$gene_symbol))) abort("Empty node map identifiers.")
  out <- unique(out)
  if (anyDuplicated(out$node)) abort("One node has multiple labels in node_map; supply a reviewed canonical mapping.")
  out
}

score_to_unit <- function(x, scale) {
  if (any(!is.finite(x)) || any(x < 0)) abort("Missing, negative or non-finite STRING confidence scores.")
  if (identical(scale, "auto")) {
    if (!length(x)) abort("No STRING edges.")
    if (max(x) > 1) {
      if (any(abs(x - round(x)) > 1e-8)) abort("Mixed or fractional 0-1000 scores: declare input$score_scale explicitly.")
      scale <- 1000
    } else if (any(x > 0 & x < 1)) scale <- 1
    else abort("All scores are 0/1: units are ambiguous. Set input$score_scale to 1 or 1000.")
  }
  scale <- suppressWarnings(as.numeric(scale))
  if (length(scale) != 1L || is.na(scale) || !scale %in% c(1, 1000)) abort("score_scale must be auto, 1 or 1000.")
  value <- x / scale
  if (any(value > 1)) abort("STRING confidence exceeds its declared scale.")
  list(value = value, scale = scale)
}

normalize_edges <- function(df, cfg) {
  # Use protein identifiers when present, preserving multiple proteins per gene.
  a <- find_column(df, c("stringId_A", "string_id_a", "protein1", "#node1", "node1", "source"), cfg$input$edge_source_column)
  b <- find_column(df, c("stringId_B", "string_id_b", "protein2", "node2", "target"), cfg$input$edge_target_column)
  score <- find_column(df, c("combined_score", "score"), cfg$input$score_column)
  names_a <- find_column(df, c("preferredName_A", "preferred_name_a"), required = FALSE)
  names_b <- find_column(df, c("preferredName_B", "preferred_name_b"), required = FALSE)
  scores <- score_to_unit(numeric_column(df[[score]], score), cfg$input$score_scale)
  source <- trimws(as.character(df[[a]])); target <- trimws(as.character(df[[b]]))
  label_a <- if (is.null(names_a)) source else trimws(as.character(df[[names_a]]))
  label_b <- if (is.null(names_b)) target else trimws(as.character(df[[names_b]]))
  names_long <- unique(data.frame(node = c(source, target), preferred_name = c(label_a, label_b)))
  names_long <- names_long[!is.na(names_long$node) & nzchar(names_long$node), , drop = FALSE]
  if (anyDuplicated(names_long$node)) abort("The same STRING endpoint has conflicting preferred names.")
  x <- data.frame(source = source, target = target, combined_score = scores$value, input_row = seq_len(nrow(df)))
  x$reason <- "retained"
  empty <- is.na(source) | is.na(target) | !nzchar(source) | !nzchar(target)
  x$reason[empty] <- "empty_endpoint"
  x$reason[!empty & source == target] <- "self_loop"
  x$reason[x$reason == "retained" & x$combined_score < cfg$network$min_confidence] <- "below_confidence"
  valid <- x[x$reason == "retained", , drop = FALSE]
  valid$source <- pmin(valid$source, valid$target) # use original values for both endpoints below
  valid$target <- pmax(source[valid$input_row], target[valid$input_row])
  valid <- valid[order(valid$source, valid$target, -valid$combined_score, valid$input_row, method = "radix"), , drop = FALSE]
  duplicate <- duplicated(valid[, c("source", "target")])
  x$reason[valid$input_row[duplicate]] <- "duplicate_undirected_edge"
  valid <- valid[!duplicate, c("source", "target", "combined_score", "input_row"), drop = FALSE]
  list(edges = valid, row_audit = x, endpoint_names = names_long,
       score_scale = scores$scale, source_column = a, target_column = b, score_column = score)
}

build_network <- function(deg, cfg, root, outdir) {
  require_packages("igraph")
  raw <- read_table(resolve_path(cfg$input$edges_file, root))
  tax <- find_column(raw, c("ncbiTaxonId", "taxon_id"), required = FALSE)
  if (!is.null(tax) && any(as.character(raw[[tax]]) != as.character(cfg$provenance$species_taxid), na.rm = TRUE)) abort("STRING export taxon differs from the declared human study.")
  obj <- normalize_edges(raw, cfg)
  write_csv(raw, file.path(outdir, "STRING_edges_raw_import.csv"))
  write_table(obj$row_audit, file.path(outdir, "STRING_edge_row_audit.tsv"))
  write_csv(obj$edges, file.path(outdir, "STRING_edges_clean.csv"))
  if (!nrow(obj$edges)) abort("No non-self interactions pass the confidence threshold.")
  map <- read_node_map(resolve_path(cfg$input$node_map_file, root))
  names_long <- obj$endpoint_names
  names_long$gene_symbol <- names_long$preferred_name
  names_long <- names_long[, c("node", "gene_symbol", "preferred_name")]
  if (!is.null(map)) {
    overlap <- match(names_long$node, map$node)
    present <- !is.na(overlap)
    names_long$gene_symbol[present] <- map$gene_symbol[overlap[present]]
    names_long <- rbind(names_long, map[!map$node %in% names_long$node, , drop = FALSE])
  }
  # Protein IDs alone cannot be treated as gene symbols for enrichment.
  bad_names <- is.na(names_long$gene_symbol) | !nzchar(names_long$gene_symbol) |
    grepl("^[0-9]+\\.ENSP", names_long$gene_symbol)
  if (any(bad_names)) {
    write_table(names_long[bad_names, , drop = FALSE], file.path(outdir, "missing_node_labels.tsv"))
    abort("Unlabelled STRING IDs. Supply preferredName columns or input$node_map_file.")
  }
  connected <- sort(unique(c(obj$edges$source, obj$edges$target)), method = "radix")
  retained <- if (cfg$network$isolate_policy == "connected_only") connected else {
    if (is.null(map)) abort("retain_mapped requires a complete node mapping table.")
    sort(unique(c(connected, map$node)), method = "radix")
  }
  nodes <- names_long[match(retained, names_long$node), , drop = FALSE]
  nodes$in_DEG <- nodes$gene_symbol %in% deg$gene_symbol
  nodes$in_retained_edges <- nodes$node %in% connected
  nodes$logFC <- deg$logFC[match(nodes$gene_symbol, deg$gene_symbol)]
  nodes$raw_p <- deg$raw_p[match(nodes$gene_symbol, deg$gene_symbol)]
  write_csv(nodes, file.path(outdir, "STRING_nodes_initial.csv"))
  membership <- data.frame(gene_symbol = deg$gene_symbol,
    in_retained_network = deg$gene_symbol %in% nodes$gene_symbol,
    mapping_status = if (is.null(map)) "mapping_unknown" else ifelse(deg$gene_symbol %in% map$gene_symbol, "mapped_in_supplied_table", "not_in_supplied_mapping"))
  write_table(membership, file.path(outdir, "DEG_network_membership.tsv"))
  write_table(data.frame(metric = c("raw_edge_rows", "retained_edges", "retained_protein_or_label_nodes", "unique_gene_symbols", "expected_nodes", "score_scale", "confidence_threshold"),
    value = c(nrow(raw), nrow(obj$edges), nrow(nodes), length(unique(nodes$gene_symbol)), cfg$network$expected_nodes %||% NA, obj$score_scale, cfg$network$min_confidence)), file.path(outdir, "network_counts.tsv"))
  writeLines(c(paste("source column:", obj$source_column), paste("target column:", obj$target_column),
               paste("score column:", obj$score_column), paste("isolate policy:", cfg$network$isolate_policy)), file.path(outdir, "edge_import_settings.txt"))
  if (!cfg$network$allow_non_DEG_nodes && any(!nodes$in_DEG)) {
    write_table(nodes[!nodes$in_DEG, , drop = FALSE], file.path(outdir, "non_DEG_nodes_to_review.tsv"))
    abort("Network contains non-DEG/alias-unmatched nodes. Review original STRING mapping; do not silently expand the DEG network.")
  }
  check_expected(nrow(nodes), cfg$network$expected_nodes, "STRING nodes")
  graph <- igraph::graph_from_data_frame(obj$edges, directed = FALSE, vertices = nodes)
  list(graph = graph, nodes = nodes, edges = obj$edges, mapping = map)
}

compute_mcc <- function(graph) {
  if (igraph::is_directed(graph)) abort("MCC implementation requires an undirected association graph.")
  # Chin et al. 2014: sum (|C|-1)! over maximal cliques containing v.
  # Enumerate maximal cliques, NOT all cliques and NOT only maximum cliques.
  # An isolated node receives zero, consistent with the degree-zero extension.
  cliques <- igraph::max_cliques(graph, min = 2L)
  score <- numeric(igraph::vcount(graph))
  sizes <- lengths(cliques)
  contributions <- factorial(sizes - 1L)
  if (any(!is.finite(contributions))) abort("MCC factorial overflow; use a verified original ranking or an arbitrary-precision implementation.")
  for (i in seq_along(cliques)) {
    vertices <- as.integer(cliques[[i]])
    score[vertices] <- score[vertices] + contributions[i]
  }
  if (any(score > 2^53)) abort("MCC exceeds exact double-integer precision. Do not resolve near ties with rounded scores; use an arbitrary-precision implementation.")
  list(score = score, summary = data.frame(maximal_cliques_size_ge2 = length(cliques),
         maximum_clique_size = if (length(sizes)) max(sizes) else 0L,
         isolated_node_MCC = 0L))
}

resolve_node_ids <- function(ids, nodes) {
  ids <- trimws(as.character(ids))
  if (anyNA(ids) || any(!nzchar(ids))) abort("Empty imported node identifier.")
  resolved <- character(length(ids))
  for (i in seq_along(ids)) {
    if (ids[i] %in% nodes$node) resolved[i] <- ids[i]
    else {
      hit <- which(nodes$gene_symbol == ids[i] | nodes$preferred_name == ids[i])
      if (length(hit) != 1L) abort("Imported identifier absent or ambiguous: ", ids[i], ". Use stable node IDs.")
      resolved[i] <- nodes$node[hit]
    }
  }
  resolved
}

import_mcc <- function(file, nodes, cfg) {
  df <- read_table(file)
  id <- find_column(df, c("node", "name", "shared name", "gene_symbol"), cfg$ranking$mcc_node_column)
  score <- find_column(df, c("MCC", "score"), cfg$ranking$mcc_score_column)
  rankcol <- find_column(df, c("rank", "MCC_rank"), cfg$ranking$mcc_rank_column, required = FALSE)
  out <- data.frame(node = resolve_node_ids(df[[id]], nodes), MCC = numeric_column(df[[score]], score))
  if (anyDuplicated(out$node) || !setequal(out$node, nodes$node)) abort("cytoHubba import must cover every network node exactly once, from the SAME graph.")
  if (any(!is.finite(out$MCC)) || any(out$MCC < 0)) abort("Invalid imported MCC scores.")
  if (!is.null(rankcol)) {
    out$imported_rank <- numeric_column(df[[rankcol]], rankcol)
    if (!setequal(out$imported_rank, seq_len(nrow(nodes)))) abort("Imported ranks must be unique integers 1..N for the full graph.")
    if (any(diff(out$MCC[order(out$imported_rank)]) > 0)) abort("Imported rank contradicts descending MCC.")
  }
  out[match(nodes$node, out$node), , drop = FALSE]
}

assign_layers <- function(nodes, cfg, root, outdir) {
  n <- nrow(nodes); inner <- cfg$layers$inner_n; inner_middle <- cfg$layers$inner_middle_n
  if (inner_middle > n) abort("Layer rank counts exceed actual network nodes; change the declared reconstruction for a different dataset.")
  if (cfg$layers$mode == "import") {
    df <- read_table(resolve_path(cfg$layers$file, root))
    id <- find_column(df, c("node", "name", "gene_symbol"))
    layer <- find_column(df, "layer")
    ids <- resolve_node_ids(df[[id]], nodes)
    values <- tolower(trimws(as.character(df[[layer]])))
    if (anyDuplicated(ids) || !setequal(ids, nodes$node) || any(!values %in% c("inner", "middle", "outer"))) abort("Layer import must contain inner/middle/outer for every node exactly once.")
    nodes$layer <- values[match(nodes$node, ids)]
    check_expected(sum(nodes$layer == "inner"), inner, "Imported inner layer")
    check_expected(sum(nodes$layer != "outer"), inner_middle, "Imported inner + middle layers")
    nodes$layer_provenance <- "imported_original_membership"
  } else {
    ordering <- order(-nodes$BC_normalized, -nodes$Degree, nodes$gene_symbol, nodes$node, method = "radix")
    position <- integer(n); position[ordering] <- seq_len(n)
    nodes$layer <- ifelse(position <= inner, "inner", ifelse(position <= inner_middle, "middle", "outer"))
    nodes$layer_provenance <- "new_BC_rank_count_reconstruction"
    # Report tied BC values at each imposed visual boundary; no numeric BC
    # threshold or original layer membership is inferred from 34/102 alone.
    ties <- do.call(rbind, lapply(c(inner, inner_middle), function(k) {
      cut <- nodes$BC_normalized[ordering[k]]
      data.frame(boundary_position = k, cutoff_BC = cut,
                 total_nodes_at_cutoff = sum(nodes$BC_normalized == cut),
                 tie_crosses_boundary = k < n && cut == nodes$BC_normalized[ordering[k + 1L]])
    }))
    write_table(ties, file.path(outdir, "BC_layer_boundary_ties.tsv"))
  }
  nodes
}

analyze_topology <- function(network, cfg, root, outdir) {
  graph <- network$graph; nodes <- network$nodes
  nodes$Degree <- as.numeric(igraph::degree(graph, mode = "all", loops = FALSE))
  nodes$Degree_normalized <- if (nrow(nodes) > 1L) nodes$Degree / (nrow(nodes) - 1L) else 0
  # Confidence is an association score, not a shortest-path distance.
  # weights=NA explicitly uses the unweighted graph, even if it has weights.
  nodes$BC_raw <- as.numeric(igraph::betweenness(graph, directed = FALSE, weights = NA, normalized = FALSE))
  nodes$BC_normalized <- if (nrow(nodes) > 2L) 2 * nodes$BC_raw / ((nrow(nodes) - 1L) * (nrow(nodes) - 2L)) else 0
  component <- igraph::components(graph)
  nodes$component <- as.integer(component$membership)
  nodes$component_size <- component$csize[nodes$component]
  computed <- if (cfg$ranking$mcc_source == "compute" || cfg$ranking$compute_mcc_crosscheck) compute_mcc(graph) else NULL
  if (!is.null(computed)) {
    nodes$MCC_computed <- computed$score
    write_table(computed$summary, file.path(outdir, "MCC_clique_summary.tsv"))
  }
  if (cfg$ranking$mcc_source == "import") {
    imported <- import_mcc(resolve_path(cfg$ranking$mcc_file, root), nodes, cfg)
    nodes$MCC <- imported$MCC
    nodes$MCC_source <- "original_cytoHubba_export"
    nodes$MCC_imported_rank <- imported$imported_rank %||% rep(NA_real_, nrow(nodes))
    if (!is.null(computed)) {
      compare <- data.frame(node = nodes$node, gene_symbol = nodes$gene_symbol,
                             MCC_imported = nodes$MCC, MCC_computed = nodes$MCC_computed,
                             same_score = abs(nodes$MCC - nodes$MCC_computed) <= 1e-8 * pmax(1, abs(nodes$MCC_computed)))
      write_table(compare, file.path(outdir, "MCC_import_crosscheck.tsv"))
      if (any(!compare$same_score)) abort("Imported MCC differs from the cleaned full graph. Check confidence filtering, node identity and graph provenance.")
    }
  } else {
    nodes$MCC <- nodes$MCC_computed
    nodes$MCC_source <- "new_R_maximal_clique_computation"
    nodes$MCC_imported_rank <- NA_real_
  }
  nodes$MCC_rank_min <- rank(-nodes$MCC, ties.method = "min")
  nodes$BC_rank_min <- rank(-nodes$BC_normalized, ties.method = "min")
  nodes$Degree_rank_min <- rank(-nodes$Degree, ties.method = "min")
  has_rank <- all(is.finite(nodes$MCC_imported_rank))
  ordering <- if (has_rank) order(nodes$MCC_imported_rank) else order(-nodes$MCC, nodes$gene_symbol, nodes$node, method = "radix")
  nodes$MCC_order <- integer(nrow(nodes)); nodes$MCC_order[ordering] <- seq_len(nrow(nodes))
  k <- cfg$ranking$top_n
  if (k < 1L || k > nrow(nodes)) abort("Invalid hub top_n for this graph.")
  cross_tie <- k < nrow(nodes) && nodes$MCC[ordering[k]] == nodes$MCC[ordering[k + 1L]]
  write_table(data.frame(top_n = k, cutoff_MCC = nodes$MCC[ordering[k]],
    cutoff_tie_crosses_boundary = cross_tie, imported_rank_resolves_tie = has_rank,
    tie_policy = cfg$ranking$boundary_ties), file.path(outdir, "MCC_top_boundary.tsv"))
  write_csv(nodes[ordering, , drop = FALSE], file.path(outdir, "MCC_all_nodes_ranking.csv"))
  if (cross_tie && !has_rank && cfg$ranking$boundary_ties == "stop") abort("MCC tie crosses the Top8 boundary. Supply the full original cytoHubba ranks, or explicitly select lexical tie resolution for a new reanalysis.")
  hubs <- nodes[ordering[seq_len(k)], , drop = FALSE]
  nodes$is_hub <- nodes$node %in% hubs$node
  actual <- sort(unique(hubs$gene_symbol), method = "radix")
  expected <- sort(unique(as.character(cfg$ranking$expected_hub_symbols)), method = "radix")
  check <- data.frame(gene_symbol = sort(unique(c(actual, expected)), method = "radix"))
  check$selected_by_MCC <- check$gene_symbol %in% actual
  check$reported_in_thesis <- check$gene_symbol %in% expected
  write_table(check, file.path(outdir, "Hub_membership_vs_thesis.tsv"))
  write_csv(hubs, file.path(outdir, "Hub_MCC_Top8.csv"))
  if (length(expected) && !setequal(actual, expected)) abort("Calculated/imported MCC Top8 membership differs from the thesis list. Historical names never override actual ranking.")
  if (length(actual) != k) abort("Top-ranked protein nodes do not represent eight unique genes; review protein-to-gene mapping before hub enrichment.")
  nodes <- assign_layers(nodes, cfg, root, outdir)
  hubs <- nodes[match(hubs$node, nodes$node), , drop = FALSE]
  hub_edges <- network$edges[network$edges$source %in% hubs$node & network$edges$target %in% hubs$node, , drop = FALSE]
  write_csv(nodes, file.path(outdir, "STRING_nodes_metrics_layers.csv"))
  write_csv(hubs, file.path(outdir, "Hub_MCC_Top8.csv"))
  write_csv(hub_edges, file.path(outdir, "Hub8_induced_edges.csv"))
  for (selection in c("inner", "inner_middle")) {
    selected <- if (selection == "inner") nodes$layer == "inner" else nodes$layer != "outer"
    write_csv(nodes[selected, , drop = FALSE], file.path(outdir, paste0("BC_", selection, "_nodes.csv")))
  }
  for (name in setdiff(names(nodes), "node")) graph <- igraph::set_vertex_attr(graph, name, value = nodes[[name]])
  igraph::write_graph(graph, file.path(outdir, "STRING_network.graphml"), format = "graphml")
  saveRDS(list(graph = graph, nodes = nodes, edges = network$edges, hubs = hubs, hub_edges = hub_edges), file.path(outdir, "network_analysis.rds"))
  list(graph = graph, nodes = nodes, edges = network$edges, hubs = hubs, hub_edges = hub_edges)
}

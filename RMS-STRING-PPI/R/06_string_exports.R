read_string_enrichment <- function(file, collection) {
  raw <- read_table(file)
  id <- find_column(raw, c("term", "term_id", "ID"))
  description <- find_column(raw, c("description", "term_description", "term description", "term_desci", "term_desc", "name"), required = FALSE)
  fdr <- find_column(raw, c("false discovery rate", "false_discovery_rate", "FDR", "p.adjust", "adjusted_p"))
  count <- find_column(raw, c("observed gene count", "observed_gene_count", "number_of_genes", "count", "count_in_network"))
  genes <- find_column(raw, c("matching proteins in your network (labels)", "matching proteins in the network (labels)", "preferredNames", "inputGenes", "genes"), required = FALSE)
  ratio <- find_column(raw, "GeneRatio", required = FALSE)
  # STRING strength is log10(observed/expected); never call it GeneRatio.
  strength <- find_column(raw, "strength", required = FALSE)
  df <- data.frame(ID = as.character(raw[[id]]),
    Description = if (is.null(description)) as.character(raw[[id]]) else as.character(raw[[description]]),
    p.adjust = numeric_column(raw[[fdr]], fdr), Count = numeric_column(raw[[count]], count),
    geneID_SYMBOL = if (is.null(genes)) rep(NA_character_, nrow(raw)) else as.character(raw[[genes]]),
    GeneRatio = if (is.null(ratio)) rep(NA_character_, nrow(raw)) else as.character(raw[[ratio]]),
    strength = if (is.null(strength)) rep(NA_real_, nrow(raw)) else numeric_column(raw[[strength]], strength),
    Category = rep(collection, nrow(raw)))
  if (any(!is.finite(df$p.adjust)) || any(df$p.adjust < 0 | df$p.adjust > 1)) abort("STRING enrichment export needs valid FDR; raw P cannot silently replace it.")
  if (any(!is.finite(df$Count)) || any(df$Count < 0 | df$Count != round(df$Count))) abort("Invalid STRING enrichment counts.")
  if (anyNA(df$ID) || any(!nzchar(df$ID)) || anyDuplicated(df$ID)) abort("Duplicate/empty STRING term IDs in one category; export each category separately.")
  if (anyNA(df$Description) || any(!nzchar(df$Description))) abort("Missing enrichment descriptions.")
  df <- df[order(df$p.adjust, -df$Count, df$ID, method = "radix"), , drop = FALSE]
  list(raw = raw, normalized = df)
}

plot_string_exports <- function(cfg, root, outdir) {
  require_packages("ggplot2")
  source <- cfg$string_exports
  writeLines(c(source$scope_label, paste("Original background:", source$background_description),
    "The exported table may contain only STRING-retained terms, not all hypotheses tested.",
    "FDR is preserved; not recalculated or replaced by raw P."), file.path(outdir, "STRING_export_scope.txt"))
  for (collection in names(source$files)) {
    obj <- read_string_enrichment(resolve_path(source$files[[collection]], root), collection)
    df <- obj$normalized
    write_csv(obj$raw, file.path(outdir, paste0(collection, "_raw_import.csv")))
    write_csv(df, file.path(outdir, paste0(collection, "_all_exported_terms.csv")))
    retained <- df[df$p.adjust <= source$bh_cutoff, , drop = FALSE]
    top <- head(retained[!duplicated(retained$Description), , drop = FALSE], source$top_n)
    write_csv(top, file.path(outdir, paste0(collection, "_top_terms_plotdata.csv")))
    title <- paste(collection, "from STRING enrichment export")
    if (!nrow(top)) p <- empty_plot(title, "No exported terms meet the declared FDR cutoff", cfg)
    else {
      top$key <- factor(top$ID, levels = rev(top$ID))
      top$negLog10FDR <- -log10(pmax(top$p.adjust, .Machine$double.xmin))
      labels <- stats::setNames(wrap_labels(top$Description, 38L), top$ID)
      p <- ggplot2::ggplot(top, ggplot2::aes(negLog10FDR, key, fill = p.adjust)) +
        ggplot2::geom_col(width = 0.72) + ggplot2::scale_y_discrete(labels = labels) +
        ggplot2::scale_fill_gradient(low = "#D73027", high = "#4575B4", name = "Exported FDR") +
        ggplot2::labs(title = title, subtitle = source$scope_label, x = expression(-log[10](FDR)), y = NULL) + academic_theme(cfg)
    }
    save_plot(p, file.path(outdir, paste0(collection, "_STRING_export")), cfg, 10.5, 6.5)
  }
}

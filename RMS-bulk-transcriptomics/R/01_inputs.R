# Input contracts: full DE table, true expression matrix, and explicit sample map.
read_analysis_bundle <- function(cfg, root) {
  path <- resolve_path(cfg$input$rdata_file, root)
  if (is.null(path) || !file.exists(path)) return(list(analysis = NULL, source = NULL))
  env <- new.env(parent = baseenv())
  load(path, envir = env)
  name <- cfg$input$analysis_object
  if (!exists(name, envir = env, inherits = FALSE)) abort("RData lacks object '", name, "'.")
  obj <- get(name, envir = env, inherits = FALSE)
  if (!is.list(obj)) abort("The analysis object must be a named list.")
  list(analysis = obj, source = path)
}

get_nested <- function(x, path) {
  for (key in path) {
    if (is.null(x) || !is.list(x) || !key %in% names(x)) return(NULL)
    x <- x[[key]]
  }
  x
}

normalize_de <- function(raw, cfg, audit_dir = NULL) {
  raw <- as.data.frame(raw, stringsAsFactors = FALSE, check.names = FALSE)
  if (!nrow(raw)) abort("The ALL-GENE differential table is empty.")
  names(raw) <- trimws(names(raw))
  if (anyDuplicated(names(raw))) abort("Duplicated DE-table column names.")
  gene_col <- cfg$input$gene_column
  if (!is.null(gene_col) && !gene_col %in% names(raw)) abort("Configured gene column is missing: ", gene_col)
  gene_col <- gene_col %||% find_column(raw, c("ID", "gene_symbol", "SYMBOL", "Gene", "GeneSymbol"), FALSE)
  if (is.null(gene_col)) {
    rn <- rownames(raw)
    if (is.null(rn) || identical(rn, as.character(seq_len(nrow(raw))))) abort("No explicit gene identifiers in the DE table.")
    gene <- rn
  } else gene <- raw[[gene_col]]
  fc_col <- find_column(raw, c("logFC", "log2FC", "log2FoldChange"))
  p_col <- find_column(raw, c("P.Value", "pvalue", "p_value"))
  fdr_col <- find_column(raw, c("adj.P.Val", "padj", "fdr", "p.adjust"), FALSE)
  avg_col <- find_column(raw, c("AveExpr", "avg_expression", "avgExpression"), FALSE)
  t_col <- find_column(raw, c("t"), FALSE)
  out <- data.frame(
    source_row = seq_len(nrow(raw)), original_gene_id = as.character(gene),
    gene_symbol = clean_gene_name(gene),
    logFC = numeric_column(raw[[fc_col]], fc_col),
    P.Value = numeric_column(raw[[p_col]], p_col), stringsAsFactors = FALSE
  )
  out$adj.P.Val <- if (is.null(fdr_col)) NA_real_ else numeric_column(raw[[fdr_col]], fdr_col)
  out$AveExpr <- if (is.null(avg_col)) NA_real_ else numeric_column(raw[[avg_col]], avg_col)
  out$t <- if (is.null(t_col)) NA_real_ else numeric_column(raw[[t_col]], t_col)
  for (name in c("Ave.ARMS", "Ave.ERMS", "B", "Z.statistics")) {
    if (name %in% names(raw)) out[[name]] <- numeric_column(raw[[name]], name)
  }
  if (any(out$P.Value < 0 | out$P.Value > 1, na.rm = TRUE)) abort("Raw P values must lie in [0,1].")
  if (any(out$adj.P.Val < 0 | out$adj.P.Val > 1, na.rm = TRUE)) abort("Adjusted P values must lie in [0,1].")
  reason <- ifelse(is.na(out$gene_symbol) | out$gene_symbol == "", "missing_gene_id",
                   ifelse(!is.finite(out$logFC), "invalid_logFC",
                           ifelse(!is.finite(out$P.Value), "invalid_raw_P", "")))
  bad <- reason != ""
  if (!is.null(audit_dir)) write_table(cbind(out[bad, , drop = FALSE], reason = reason[bad]),
                                      file.path(audit_dir, "excluded_de_rows.tsv"))
  out <- out[!bad, , drop = FALSE]
  if (!nrow(out)) abort("No valid genes remain in the differential table.")
  # Missing AveExpr, t, or FDR does not remove an otherwise valid raw-P DEG.
  if (is.null(fdr_col)) {
    out$adj.P.Val <- stats::p.adjust(out$P.Value, method = "BH")
    out$fdr_provenance <- "BH_recomputed_over_valid_rows"
  } else out$fdr_provenance <- "imported"
  if (cfg$input$logfc_direction == "ERMS_minus_ARMS") {
    out$logFC <- -out$logFC
    out$t <- -out$t
    if ("Z.statistics" %in% names(out)) out$Z.statistics <- -out$Z.statistics
    message("Explicitly reversing input contrast to ARMS minus ERMS.")
  }
  duplicate <- duplicated(out$gene_symbol) | duplicated(out$gene_symbol, fromLast = TRUE)
  if (any(duplicate)) {
    if (!is.null(audit_dir)) write_table(out[duplicate, , drop = FALSE], file.path(audit_dir, "duplicate_de_symbols.tsv"))
    if (cfg$input$duplicate_symbol_policy == "error") abort(
      "Repeated gene symbols in the DE table; inspect duplicate_de_symbols.tsv. ",
      "Set duplicate_symbol_policy='best_p' only if appropriate for the original analysis."
    )
    out <- out[order(out$P.Value, -abs(out$logFC), out$gene_symbol, out$source_row, method = "radix"), , drop = FALSE]
    discarded <- out[duplicated(out$gene_symbol), , drop = FALSE]
    if (!is.null(audit_dir)) write_table(discarded, file.path(audit_dir, "discarded_duplicate_de_rows.tsv"))
    out <- out[!duplicated(out$gene_symbol), , drop = FALSE]
  }
  if (all(c("Ave.ARMS", "Ave.ERMS") %in% names(out))) {
    delta <- out$Ave.ARMS - out$Ave.ERMS
    ok <- is.finite(delta) & is.finite(out$logFC)
    correlation <- if (sum(ok) > 2 && stats::sd(delta[ok]) > 0 && stats::sd(out$logFC[ok]) > 0) stats::cor(delta[ok], out$logFC[ok]) else NA_real_
    message("Contrast direction correlation with Ave.ARMS-Ave.ERMS: ", signif(correlation, 5))
    if (is.finite(correlation) && correlation < 0) abort("The configured contrast direction contradicts the supplied group means.")
  }
  rownames(out) <- NULL
  out
}

read_de_input <- function(cfg, root, bundle, audit_dir) {
  if (!is.null(cfg$input$de_table_file)) {
    path <- resolve_path(cfg$input$de_table_file, root)
    raw <- read_table(path)
  } else {
    path <- bundle$source
    raw <- get_nested(bundle$analysis, c("DE", cfg$input$contrast))
    if (is.null(raw)) abort(
      "Cannot locate the full precomputed differential table. Supply ",
      "data/input/analysis.par.rdata with analysis.par$DE[['", cfg$input$contrast,
      "']], or set input$de_table_file to an ALL-GENE CSV/TSV. A 432-row DEG-only list is insufficient for GO background and GSEA."
    )
  }
  list(de = normalize_de(raw, cfg, audit_dir), source = path)
}

read_sample_metadata <- function(cfg, root) {
  file <- resolve_path(cfg$input$sample_metadata_file, root)
  raw <- read_table(file, cfg$input$metadata_sheet)
  id <- cfg$input$metadata_sample_column
  subtype <- cfg$input$metadata_subtype_column
  if (!all(c(id, subtype) %in% names(raw))) abort("Sample metadata must contain the configured identifier and subtype columns: ", id, ", ", subtype)
  out <- raw
  out$sample_id <- trimws(as.character(raw[[id]]))
  values <- toupper(trimws(as.character(raw[[subtype]])))
  # Explicit, documented subtype names. Fusion status is never inferred here.
  out$subtype <- ifelse(values %in% c("ARMS", "ALVEOLAR", "ALVEOLAR RMS", "ALVEOLAR RHABDOMYOSARCOMA"), "ARMS",
                        ifelse(values %in% c("ERMS", "EMBRYONAL", "EMBRYONAL RMS", "EMBRYONAL RHABDOMYOSARCOMA"), "ERMS", NA_character_))
  if (anyNA(out$subtype)) abort("Unrecognized or missing subtype labels; curate an ARMS/ERMS sample table before running.")
  if (anyNA(out$sample_id) || any(out$sample_id == "")) abort("Missing sample IDs in metadata.")
  if (anyDuplicated(out$sample_id)) abort("Sample IDs must be unique biological samples in metadata.")
  label <- cfg$input$metadata_label_column
  out$display_name <- if (!is.null(label) && label %in% names(raw)) as.character(raw[[label]]) else out$sample_id
  bad_label <- is.na(out$display_name) | out$display_name == ""
  out$display_name[bad_label] <- out$sample_id[bad_label]
  counts <- table(factor(out$subtype, levels = c("ARMS", "ERMS")))
  if (any(counts < cfg$de$minimum_group_n)) abort("Each subtype needs at least ", cfg$de$minimum_group_n, " biological samples.")
  list(metadata = out, source = file)
}

numeric_matrix <- function(x) {
  out <- as.matrix(x)
  values <- suppressWarnings(as.numeric(out))
  if (length(values) != length(out) || any(!is.finite(values))) abort("Expression matrix contains missing, infinite, or non-numeric values.")
  matrix(values, nrow = nrow(out), ncol = ncol(out), dimnames = dimnames(out))
}

read_expression <- function(cfg, root, bundle, meta, audit_dir) {
  file <- resolve_path(cfg$input$expression_file, root)
  raw <- if (is.null(file)) get_nested(bundle$analysis, cfg$input$rdata_expression_path) else {
    if (tolower(tools::file_ext(file)) == "rds") readRDS(file) else read_table(file)
  }
  source <- file %||% bundle$source
  if (is.null(raw)) abort("Real expression data are required for TOP50/limma. Set input$expression_file or supply analysis.par$exp; no simulated heatmap is available.")
  if (inherits(raw, "ExpressionSet")) {
    require_packages("Biobase")
    raw <- Biobase::exprs(raw)
  }
  orientation <- cfg$input$expression_orientation
  if (is.matrix(raw) || inherits(raw, "Matrix")) {
    raw <- as.matrix(raw)
    if (is.null(rownames(raw)) || is.null(colnames(raw))) abort("Expression matrices require explicit row and column identifiers.")
    if (orientation == "auto") {
      row_hits <- sum(rownames(raw) %in% meta$sample_id)
      col_hits <- sum(colnames(raw) %in% meta$sample_id)
      if (row_hits > 0 && col_hits == 0) orientation <- "samples_by_genes"
      else if (col_hits > 0 && row_hits == 0) orientation <- "genes_by_samples"
      else abort("Cannot infer matrix orientation from exact sample identifiers; configure it explicitly.")
    }
    mat <- if (orientation == "samples_by_genes") t(raw) else raw
  } else if (is.data.frame(raw)) {
    if (anyDuplicated(names(raw))) abort("Duplicated expression-table column names.")
    sample_col <- cfg$input$expression_sample_column
    if (orientation == "auto") {
      row_hits <- if (sample_col %in% names(raw)) sum(as.character(raw[[sample_col]]) %in% meta$sample_id) else 0L
      col_hits <- sum(names(raw) %in% meta$sample_id)
      if (row_hits > 0 && col_hits == 0) orientation <- "samples_by_genes"
      else if (col_hits > 0 && row_hits == 0) orientation <- "genes_by_samples"
      else abort("Cannot infer expression orientation; set it and the identifier column explicitly.")
    }
    if (orientation == "samples_by_genes") {
      if (!sample_col %in% names(raw)) abort("Expression sample ID column missing: ", sample_col)
      if (cfg$input$default_model_entries_only && "IsDefaultEntryForModel" %in% names(raw)) {
        flag <- tolower(as.character(raw$IsDefaultEntryForModel))
        if (anyNA(flag) || any(!flag %in% c("true", "false", "1", "0", "t", "f"))) abort("Invalid IsDefaultEntryForModel flags.")
        raw <- raw[flag %in% c("true", "1", "t"), , drop = FALSE]
      }
      ids <- trimws(as.character(raw[[sample_col]]))
      gene_cols <- setdiff(names(raw), c(sample_col, cfg$input$expression_metadata_columns))
      if (!length(gene_cols)) abort("No expression gene columns remain after excluding metadata.")
      # Read only selected biological samples; unknown metadata fields must be
      # explicitly excluded rather than coerced into numerical gene expression.
      keep <- ids %in% meta$sample_id
      mat <- t(numeric_matrix(raw[keep, gene_cols, drop = FALSE]))
      colnames(mat) <- ids[keep]
      rownames(mat) <- gene_cols
    } else {
      gene_col <- cfg$input$expression_gene_column %||% names(raw)[1]
      if (!gene_col %in% names(raw)) abort("Expression gene ID column missing: ", gene_col)
      sample_cols <- intersect(meta$sample_id, setdiff(names(raw), gene_col))
      if (!length(sample_cols)) abort("No exact sample-ID matches in the expression table.")
      mat <- numeric_matrix(raw[, sample_cols, drop = FALSE])
      rownames(mat) <- as.character(raw[[gene_col]])
    }
  } else abort("Expression input must be a matrix, table, or Biobase ExpressionSet.")
  rownames(mat) <- clean_gene_name(rownames(mat))
  colnames(mat) <- trimws(colnames(mat))
  if (anyNA(rownames(mat)) || any(rownames(mat) == "")) abort("Missing expression gene IDs.")
  if (anyNA(colnames(mat)) || any(colnames(mat) == "")) abort("Missing expression sample IDs.")
  if (anyDuplicated(colnames(mat))) abort("Repeated expression sample IDs; resolve sequencing/technical replicates before analysis.")
  missing <- setdiff(meta$sample_id, colnames(mat))
  if (length(missing)) {
    write_table(data.frame(sample_id = missing), file.path(audit_dir, "missing_expression_samples.tsv"))
    abort("Metadata samples absent from expression data: ", paste(head(missing, 10), collapse = ", "))
  }
  mat <- numeric_matrix(mat[, meta$sample_id, drop = FALSE])
  if (anyDuplicated(rownames(mat))) {
    dups <- unique(rownames(mat)[duplicated(rownames(mat))])
    write_table(data.frame(gene_symbol = dups), file.path(audit_dir, "duplicate_expression_genes.tsv"))
    if (cfg$input$duplicate_expression_genes == "error") abort("Duplicated expression gene symbols; curate them or explicitly select duplicate_expression_genes='mean'.")
  }
  if (any(mat < 0)) abort("TPM and log2(TPM+1) must be non-negative. Do not supply scaled/residual expression for this workflow.")
  if (cfg$input$expression_scale == "tpm") mat <- log2(mat + 1)
  if (anyDuplicated(rownames(mat))) {
    ids <- rownames(mat)
    mat <- rowsum(mat, group = ids, reorder = FALSE)
    mat <- mat / as.numeric(table(factor(ids, levels = rownames(mat))))
  }
  list(matrix = mat, source = source, orientation = orientation)
}

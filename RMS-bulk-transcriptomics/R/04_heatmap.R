# True sample-level TOP50 plots. Selection and matrix values are fully exported.
rank_deg_table <- function(deg, rank_by) {
  order_index <- if (rank_by == "abs_logfc") {
    order(-abs(deg$logFC), deg$P.Value, deg$gene_symbol, method = "radix")
  } else order(deg$P.Value, -abs(deg$logFC), deg$gene_symbol, method = "radix")
  deg[order_index, , drop = FALSE]
}

row_z <- function(mat) {
  means <- rowMeans(mat)
  sd_values <- apply(mat, 1, stats::sd)
  if (any(!is.finite(sd_values) | sd_values == 0)) abort("TOP50 contains genes with zero/invalid variance in the selected real samples.")
  z <- sweep(sweep(mat, 1, means, "-"), 1, sd_values, "/")
  dimnames(z) <- dimnames(mat)
  z
}

group_column_order <- function(z, metadata, cluster = TRUE) {
  unlist(lapply(c("ARMS", "ERMS"), function(group) {
    idx <- which(metadata$subtype == group)
    if (cluster && length(idx) > 1L) idx <- idx[stats::hclust(stats::dist(t(z[, idx, drop = FALSE])), method = "complete")$order]
    idx
  }), use.names = FALSE)
}

style_heatmap_text <- function(grob, family) {
  if (inherits(grob, "text")) grob$gp <- utils::modifyList(grob$gp %||% grid::gpar(),
                                                         grid::gpar(col = "black", fontfamily = family, fontface = "bold"))
  if (!is.null(grob$grobs)) grob$grobs <- lapply(grob$grobs, style_heatmap_text, family = family)
  if (!is.null(grob$children)) {
    grob$children <- do.call(grid::gList, lapply(grob$children, style_heatmap_text, family = family))
  }
  grob
}

plot_top50 <- function(deg, expression, metadata, cfg, outdir, audit_dir) {
  require_packages(c("pheatmap", "ggplot2"))
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  ranked <- rank_deg_table(deg, cfg$heatmap$rank_by)
  if (nrow(ranked) < cfg$heatmap$n) abort("Fewer than ", cfg$heatmap$n, " true DEGs are available; cannot label this plot TOP", cfg$heatmap$n, ".")
  requested <- head(ranked, cfg$heatmap$n)
  write_csv(requested, file.path(outdir, "Top50_requested_genes.csv"))
  missing <- setdiff(requested$gene_symbol, rownames(expression))
  write_table(data.frame(gene_symbol = missing), file.path(audit_dir, "Top50_missing_expression_genes.tsv"))
  if (cfg$heatmap$selection == "strict") {
    if (length(missing)) abort(
      "Selected TOP50 genes are absent from real expression: ", paste(head(missing, 10), collapse = ", "),
      ". Use the matched all-gene matrix, or explicitly select heatmap$selection='available' (a different gene list)."
    )
    selected <- requested
  } else {
    selected <- head(ranked[ranked$gene_symbol %in% rownames(expression), , drop = FALSE], cfg$heatmap$n)
    if (nrow(selected) < cfg$heatmap$n) abort("Fewer than the requested TOP50 DEGs are measurable in this real matrix.")
  }
  mat <- expression[selected$gene_symbol, metadata$sample_id, drop = FALSE]
  z <- row_z(mat)
  idx <- group_column_order(z, metadata, cfg$heatmap$cluster_within_subtype)
  mat <- mat[, idx, drop = FALSE]
  z <- z[, idx, drop = FALSE]
  meta <- metadata[idx, , drop = FALSE]
  display <- pmax(-cfg$heatmap$z_limit, pmin(cfg$heatmap$z_limit, z))
  # R's pmax/pmin can drop dimensions when the first argument is scalar.
  display <- matrix(display, nrow = nrow(z), ncol = ncol(z), dimnames = dimnames(z))
  ann <- data.frame(Subtype = factor(meta$subtype, levels = c("ARMS", "ERMS")), row.names = meta$sample_id)
  row_cluster <- if (cfg$heatmap$cluster_rows && nrow(z) > 1) stats::hclust(stats::dist(z), method = "complete") else FALSE
  label <- paste0("TOP", nrow(selected), " DEGs; ", if (cfg$heatmap$rank_by == "abs_logfc") "ranked by |log2FC|" else "ranked by raw P")
  if (cfg$input$heatmap_cohort_relation == "external_visualization") label <- paste(label, "(external expression)")
  ph <- pheatmap::pheatmap(
    display, color = grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
    breaks = seq(-cfg$heatmap$z_limit, cfg$heatmap$z_limit, length.out = 101), scale = "none",
    cluster_rows = row_cluster, cluster_cols = FALSE, annotation_col = ann,
    annotation_colors = list(Subtype = c(ARMS = cfg$plots$arms, ERMS = cfg$plots$erms)),
    gaps_col = sum(meta$subtype == "ARMS"), border_color = NA,
    show_rownames = TRUE, show_colnames = cfg$heatmap$show_sample_names,
    labels_col = meta$display_name, fontsize = cfg$heatmap$font_size,
    fontsize_row = cfg$heatmap$gene_font_size, fontsize_col = cfg$heatmap$sample_font_size,
    angle_col = 90, main = label, silent = TRUE
  )
  grob <- style_heatmap_text(ph$gtable, cfg$plots$family)
  save_plot(grob, file.path(outdir, "Top50_heatmap"), cfg, cfg$heatmap$width, cfg$heatmap$height)
  write_csv(selected, file.path(outdir, "Top50_selected_genes.csv"))
  write_csv(mat, file.path(outdir, "Top50_expression_log2TPMplus1.csv"), row.names = TRUE)
  write_csv(z, file.path(outdir, "Top50_rowZ_unclipped.csv"), row.names = TRUE)
  write_csv(display, file.path(outdir, "Top50_rowZ_display_clipped.csv"), row.names = TRUE)
  write_table(meta, file.path(outdir, "Matched_samples_plot_order.tsv"))
  row_order <- if (inherits(row_cluster, "hclust")) row_cluster$order else seq_len(nrow(z))
  write_table(data.frame(plot_row = seq_along(row_order), gene_symbol = rownames(z)[row_order]), file.path(outdir, "Top50_heatmap_row_order.tsv"))
  saveRDS(list(expression = mat, z = z, display = display, selected = selected,
                metadata = meta, row_cluster = row_cluster, cohort_relation = cfg$input$heatmap_cohort_relation),
           file.path(outdir, "Top50_heatmap_data.rds"))
  delta <- rowMeans(mat[, meta$subtype == "ARMS", drop = FALSE]) - rowMeans(mat[, meta$subtype == "ERMS", drop = FALSE])
  check <- data.frame(gene_symbol = selected$gene_symbol, DE_logFC = selected$logFC,
                       expression_mean_difference_ARMS_minus_ERMS = unname(delta))
  write_table(check, file.path(audit_dir, "Top50_expression_direction_check.tsv"))
  message("Heatmap uses ", nrow(mat), " genes and ", ncol(mat), " true samples (ARMS ", sum(meta$subtype == "ARMS"), "; ERMS ", sum(meta$subtype == "ERMS"), ").")
  bar <- selected
  bar$key <- factor(bar$gene_symbol, levels = rev(bar$gene_symbol))
  p <- ggplot2::ggplot(bar, ggplot2::aes(logFC, key, fill = direction)) +
    ggplot2::geom_col(width = 0.65) + ggplot2::geom_vline(xintercept = 0, linewidth = cfg$plots$border_mm) +
    ggplot2::scale_fill_manual(values = c(ARMS_high = cfg$plots$arms, ERMS_high = cfg$plots$erms), name = NULL,
                                labels = c(ARMS_high = "ARMS-high", ERMS_high = "ERMS-high")) +
    ggplot2::labs(title = label, x = "log2 fold change (ARMS - ERMS)", y = NULL) + academic_theme(cfg)
  save_plot(p, file.path(outdir, "Top50_signed_logFC_bar"), cfg, width = 10, height = 14)
  invisible(selected)
}

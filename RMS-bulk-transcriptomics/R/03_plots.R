# Publication plots; color meanings are explicit and statistics remain signed.
academic_theme <- function(cfg) {
  ggplot2::theme_bw(base_size = cfg$plots$base_size, base_family = cfg$plots$family) +
    ggplot2::theme(
      text = ggplot2::element_text(color = "black", face = "bold"),
      plot.title = ggplot2::element_text(size = cfg$plots$title_size, hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = cfg$plots$subtitle_size, hjust = 0.5),
      axis.text = ggplot2::element_text(size = cfg$plots$axis_text_size, color = "black"),
      axis.title = ggplot2::element_text(size = cfg$plots$base_size),
      legend.text = ggplot2::element_text(size = 12, color = "black"),
      legend.title = ggplot2::element_text(size = 13),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", linewidth = cfg$plots$border_mm),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = cfg$plots$border_mm),
      legend.position = "right",
      plot.margin = ggplot2::margin(12, 18, 12, 12)
    )
}

save_plot <- function(p, stem, cfg, width = NULL, height = NULL) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  width <- width %||% cfg$plots$width
  height <- height %||% cfg$plots$height
  ggplot2::ggsave(paste0(stem, ".png"), p, width = width, height = height,
                  dpi = cfg$plots$dpi, bg = "white", limitsize = FALSE)
  device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = width, height = height,
                  device = device, bg = "white", limitsize = FALSE)
}

no_result_plot <- function(title, text, cfg) {
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = text,
                                      family = cfg$plots$family, fontface = "bold", size = 4.5) +
    ggplot2::labs(title = title) + academic_theme(cfg) +
    ggplot2::theme(axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                    axis.ticks = ggplot2::element_blank())
}

plot_de <- function(de, cfg, outdir, audit_dir) {
  require_packages(c("ggplot2", "ggrepel"))
  colors <- c(ARMS_high = cfg$plots$arms, ERMS_high = cfg$plots$erms,
              Not_significant = cfg$plots$nonsignificant)
  levels <- c("ARMS_high", "ERMS_high", "Not_significant")
  counts <- vapply(levels, function(level) sum(de$direction == level), integer(1))
  names(counts) <- levels
  labels <- paste0(c("ARMS-high", "ERMS-high", "Not significant"), " (n=", counts, ")")
  color_scale <- ggplot2::scale_color_manual(values = colors, breaks = levels, labels = labels,
                                             drop = FALSE, name = NULL)
  bg <- de[!de$is_DEG, , drop = FALSE]
  sig <- de[de$is_DEG, , drop = FALSE]
  requested <- cfg$plots$labels
  label <- de[de$gene_symbol %in% requested, , drop = FALSE]
  label_audit <- data.frame(gene_symbol = requested,
                            present = requested %in% de$gene_symbol,
                            passes_DEG_cutoff = requested %in% sig$gene_symbol)
  write_table(label_audit, file.path(audit_dir, "figure_label_check.tsv"))
  label_layer <- function(data, x, y) {
    ggrepel::geom_text_repel(
      data = data, ggplot2::aes(x = .data[[x]], y = .data[[y]], label = gene_symbol),
      size = 4.2, color = "black", fontface = "bold", family = cfg$plots$family,
      seed = cfg$seed, min.segment.length = 0, segment.color = "grey30",
      segment.size = cfg$plots$border_mm, box.padding = 0.4, point.padding = 0.25,
      max.overlaps = Inf, max.time = 2
    )
  }
  subtitle <- sprintf("Raw P < %g; |log2FC| > %g; %d DEGs", cfg$de$p_cutoff,
                       cfg$de$abs_logfc_cutoff, sum(de$is_DEG))
  volcano <- ggplot2::ggplot() +
    ggplot2::geom_point(data = bg, ggplot2::aes(logFC, negLog10P, color = direction), size = 1.2, alpha = 0.55) +
    ggplot2::geom_point(data = sig, ggplot2::aes(logFC, negLog10P, color = direction), size = 1.9, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = c(-1, 1) * cfg$de$abs_logfc_cutoff,
                        linetype = "dashed", linewidth = cfg$plots$border_mm) +
    ggplot2::geom_hline(yintercept = -log10(cfg$de$p_cutoff), linetype = "dashed",
                        linewidth = cfg$plots$border_mm) +
    label_layer(label, "logFC", "negLog10P") + color_scale +
    ggplot2::labs(title = "ARMS vs ERMS: differential expression", subtitle = subtitle,
                   x = expression(log[2]~"fold change (ARMS - ERMS)"), y = expression(-log[10]~"raw P")) +
    academic_theme(cfg)
  save_plot(volcano, file.path(outdir, "DEG_volcano"), cfg)

  ma <- de[is.finite(de$AveExpr), , drop = FALSE]
  excluded <- de[!is.finite(de$AveExpr), c("gene_symbol", "AveExpr"), drop = FALSE]
  write_table(excluded, file.path(audit_dir, "MA_excluded_missing_AveExpr.tsv"))
  if (!nrow(ma)) abort("MA requires genuine AveExpr values from the original analysis; these cannot be inferred from logFC.")
  if (nrow(excluded)) warning(nrow(excluded), " genes omitted only from MA because AveExpr is missing.", call. = FALSE)
  ma_plot <- ggplot2::ggplot() +
    ggplot2::geom_point(data = ma[!ma$is_DEG, , drop = FALSE], ggplot2::aes(AveExpr, logFC, color = direction), size = 1.2, alpha = 0.55) +
    ggplot2::geom_point(data = ma[ma$is_DEG, , drop = FALSE], ggplot2::aes(AveExpr, logFC, color = direction), size = 1.9, alpha = 0.85) +
    ggplot2::geom_hline(yintercept = c(-1, 1) * cfg$de$abs_logfc_cutoff,
                        linetype = "dashed", linewidth = cfg$plots$border_mm) +
    label_layer(ma[ma$gene_symbol %in% requested, , drop = FALSE], "AveExpr", "logFC") + color_scale +
    ggplot2::labs(title = "ARMS vs ERMS: MA plot", subtitle = subtitle,
                   x = "Average expression (imported AveExpr)", y = expression(log[2]~"fold change (ARMS - ERMS)")) +
    academic_theme(cfg)
  save_plot(ma_plot, file.path(outdir, "DEG_MA"), cfg)
}

plot_ora <- function(significant, collection, group, cfg, stem) {
  top <- head(significant[order(significant$p.adjust, significant$pvalue,
                                -significant$Count, significant$ID), , drop = FALSE], cfg$enrichment$top_terms)
  title <- paste(collection, "enrichment:", gsub("_", " ", group))
  if (!nrow(top)) {
    p <- no_result_plot(title, "No terms pass the configured ORA cutoffs", cfg)
    save_plot(p, paste0(stem, "_bar"), cfg, width = 11, height = 5)
    save_plot(p, paste0(stem, "_dot"), cfg, width = 11, height = 5)
    return(invisible(NULL))
  }
  top$key <- factor(top$ID, levels = rev(top$ID))
  descriptions <- stats::setNames(vapply(top$Description, function(x) paste(strwrap(x, width = 48), collapse = "\n"), character(1)), top$ID)
  top$neglog10FDR <- -log10(pmax(top$p.adjust, .Machine$double.xmin))
  top$GeneRatio_numeric <- vapply(strsplit(as.character(top$GeneRatio), "/", fixed = TRUE),
                                   function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
  height <- max(5, 2.5 + nrow(top) * 0.5)
  bar <- ggplot2::ggplot(top, ggplot2::aes(neglog10FDR, key, fill = Count)) +
    ggplot2::geom_col(width = 0.55) +
    ggplot2::scale_fill_gradient(low = cfg$plots$light_blue, high = cfg$plots$light_red, name = "Gene count") +
    ggplot2::scale_y_discrete(labels = descriptions) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(title = title, x = expression(-log[10]~"BH-adjusted P"), y = NULL) + academic_theme(cfg)
  dot <- ggplot2::ggplot(top, ggplot2::aes(GeneRatio_numeric, key, size = Count, color = p.adjust)) +
    ggplot2::geom_point(alpha = 0.9) +
    ggplot2::scale_y_discrete(labels = descriptions) +
    ggplot2::scale_color_gradient(low = cfg$plots$light_red, high = cfg$plots$light_blue, name = "BH-adjusted P") +
    ggplot2::scale_size_continuous(range = c(3, 8), name = "Gene count") +
    ggplot2::labs(title = title, x = "Gene ratio (annotated query genes)", y = NULL) + academic_theme(cfg)
  save_plot(bar, paste0(stem, "_bar"), cfg, width = 12, height = height)
  save_plot(dot, paste0(stem, "_dot"), cfg, width = 12, height = height)
}

plot_gsea <- function(result, pathways, ranks, collection, cfg, outdir) {
  sig <- result[is.finite(result$p.adjust) & result$p.adjust < cfg$enrichment$gsea_fdr_cutoff & is.finite(result$NES), , drop = FALSE]
  # Up to TOP_N per direction; signs are retained in both graph and table.
  positive <- head(sig[sig$NES > 0, , drop = FALSE], cfg$enrichment$top_terms)
  negative <- head(sig[sig$NES < 0, , drop = FALSE], cfg$enrichment$top_terms)
  top <- rbind(negative, positive)
  stem <- file.path(outdir, paste0("GSEA_", collection))
  if (!nrow(top)) {
    save_plot(no_result_plot(paste(collection, "GSEA"), "No gene sets pass the configured GSEA FDR cutoff", cfg),
               paste0(stem, "_NES_bar"), cfg, width = 12, height = 5)
    return(invisible(NULL))
  }
  top <- top[order(top$NES, top$ID), , drop = FALSE]
  top$key <- factor(top$ID, levels = top$ID)
  top$direction <- ifelse(top$NES > 0, "ARMS enriched", "ERMS enriched")
  descriptions <- stats::setNames(vapply(top$Description, function(x) paste(strwrap(x, 48), collapse = "\n"), character(1)), top$ID)
  p <- ggplot2::ggplot(top, ggplot2::aes(NES, key, fill = direction)) +
    ggplot2::geom_col(width = 0.55) + ggplot2::geom_vline(xintercept = 0, linewidth = cfg$plots$border_mm) +
    ggplot2::scale_fill_manual(values = c("ARMS enriched" = cfg$plots$light_red, "ERMS enriched" = cfg$plots$light_blue), name = NULL) +
    ggplot2::scale_y_discrete(labels = descriptions) +
    ggplot2::labs(title = paste(collection, "GSEA"), subtitle = sprintf("BH FDR < %g; all tested genes ranked by %s", cfg$enrichment$gsea_fdr_cutoff, cfg$enrichment$gsea_rank_statistic),
                   x = "Normalized enrichment score (NES)", y = NULL) + academic_theme(cfg)
  save_plot(p, paste0(stem, "_NES_bar"), cfg, width = 12, height = max(5, 2.5 + nrow(top) * 0.46))
  p_dot <- ggplot2::ggplot(top, ggplot2::aes(NES, key, color = p.adjust, size = Count)) +
    ggplot2::geom_point() + ggplot2::geom_vline(xintercept = 0, linewidth = cfg$plots$border_mm) +
    ggplot2::scale_y_discrete(labels = descriptions) +
    ggplot2::scale_color_gradient(low = cfg$plots$light_red, high = cfg$plots$light_blue, name = "BH FDR") +
    ggplot2::scale_size_continuous(range = c(3, 8), name = "Leading-edge genes") +
    ggplot2::labs(title = paste(collection, "GSEA"), x = "Normalized enrichment score (NES)", y = NULL) + academic_theme(cfg)
  save_plot(p_dot, paste0(stem, "_NES_dot"), cfg, width = 12, height = max(5, 2.5 + nrow(top) * 0.46))
  curves <- rbind(head(positive, cfg$enrichment$gsea_curve_n_per_direction), head(negative, cfg$enrichment$gsea_curve_n_per_direction))
  for (i in seq_len(nrow(curves))) {
    id <- curves$ID[i]
    curve <- fgsea::plotEnrichment(pathways[[id]], ranks, gseaParam = cfg$enrichment$gsea_weight) +
      ggplot2::labs(title = paste(strwrap(curves$Description[i], 70), collapse = "\n"),
                     subtitle = sprintf("NES = %.3f; BH FDR = %.3g", curves$NES[i], curves$p.adjust[i]),
                     x = "Rank in all-gene list (ARMS-high to ERMS-high)") + academic_theme(cfg)
    save_plot(curve, file.path(outdir, "curves", paste0(collection, "_", gsub("[^A-Za-z0-9_-]", "_", id))),
               cfg, width = 10, height = 7)
  }
}

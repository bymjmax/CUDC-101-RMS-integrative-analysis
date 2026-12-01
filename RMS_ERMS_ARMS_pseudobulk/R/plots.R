draw_diagnostics <- function(primary, out, font, seed) {
  families <- systemfonts::system_fonts()$family
  if (font != "sans" && !tolower(font) %in% tolower(families)) {
    message(font, " unavailable. Using system sans-serif.")
    font <- "sans"
  }
  if (!capabilities("cairo")) font <- "sans"
  plot_theme <- theme_classic(base_family = font, base_size = 8) +
    theme(plot.title = element_text(face = "bold", size = 9))
  save_pair <- function(p, prefix, width) {
    if (capabilities("cairo")) {
      ggsave(file.path(out, paste0(prefix, ".pdf")), p, width = width, height = 105,
             units = "mm", device = grDevices::cairo_pdf, family = font)
    } else {
      ggsave(file.path(out, paste0(prefix, ".pdf")), p + theme(text = element_text(family = "sans")),
             width = width, height = 105, units = "mm", device = grDevices::pdf, family = "sans")
    }
    ggsave(file.path(out, paste0(prefix, ".png")), p, width = width, height = 105,
           units = "mm", dpi = 400, device = ragg::agg_png)
  }
  ex <- primary$expression
  top <- head(order(apply(ex, 1, var), decreasing = TRUE), 500)
  pca <- prcomp(t(ex[top, , drop = FALSE]), scale. = FALSE)
  pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  m <- primary$metadata
  stopifnot(identical(rownames(pca$x), m$sample_id))
  pts <- cbind(as.data.frame(m), as.data.frame(pca$x[, 1:2]))
  pts$label <- sub("GSM5390", "", pts$sample_id, fixed = TRUE)
  p <- ggplot(pts, aes(PC1, PC2, color = subtype, shape = recent_chemo)) +
    geom_point(size = 2.2) +
    ggrepel::geom_text_repel(aes(label = label), size = 2.1, family = font, max.overlaps = Inf, seed = seed) +
    scale_color_manual(values = c(ERMS = "#2869A0", ARMS = "#B53648")) +
    labs(title = "Malignant pseudobulk: sample PCA", x = sprintf("PC1 (%.1f%%)", pct[1]),
         y = sprintf("PC2 (%.1f%%)", pct[2]), shape = "Recent chemotherapy", color = "Subtype") + plot_theme
  save_pair(p, "QC_PCA", 150)
  tab <- copy(primary$results)
  tab[, plot_class := fifelse(DE_FDR05_absLog2FC1, direction, "Other")]
  labels <- tab[DE_FDR05_absLog2FC1 == TRUE][order(FDR), head(.SD, 4), by = direction]
  v <- ggplot(tab, aes(logFC, -log10(pmax(FDR, 1e-300)), color = plot_class)) +
    geom_point(size = 0.5, alpha = 0.65) +
    geom_vline(xintercept = c(-1, 1), linetype = 2, linewidth = 0.25, color = "#777777") +
    geom_hline(yintercept = -log10(0.05), linetype = 2, linewidth = 0.25, color = "#777777") +
    ggrepel::geom_text_repel(data = labels, aes(label = gene), size = 2.2, family = font,
                             max.overlaps = Inf, seed = seed, show.legend = FALSE) +
    scale_color_manual(values = c(ERMS_higher = "#2869A0", ARMS_higher = "#B53648", Other = "#C5C8CC")) +
    labs(title = "ARMS versus ERMS: malignant pseudobulk", x = "log2 fold change (ARMS / ERMS)",
         y = "-log10 BH FDR", color = NULL) + plot_theme
  save_pair(v, "DE_volcano", 130)
  font
}

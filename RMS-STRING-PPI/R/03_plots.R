academic_theme <- function(cfg) {
  ggplot2::theme_bw(base_size = cfg$plots$base_size, base_family = cfg$plots$family) +
    ggplot2::theme(text = ggplot2::element_text(colour = "black"),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      axis.text = ggplot2::element_text(face = "bold", colour = "black"),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.27),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}
save_plot <- function(plot, stem, cfg, width = 10.5, height = 8) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  # Own and close each device explicitly before checksums are computed.
  # This also avoids version-dependent ggsave device restoration behaviour.
  draw <- function(open_device) {
    open_device()
    device_id <- grDevices::dev.cur()
    on.exit({
      if (device_id %in% grDevices::dev.list()) grDevices::dev.off(device_id)
    })
    print(plot)
  }
  draw(function() {
    if (cfg$plots$family %in% c("sans", "serif", "mono")) {
      grDevices::pdf(paste0(stem, ".pdf"), width = width, height = height,
        family = cfg$plots$family, bg = "white", useDingbats = FALSE)
    } else {
      if (!capabilities("cairo")) abort("A custom font requires a Cairo PDF device.")
      grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width, height = height,
        family = cfg$plots$family, bg = "white")
    }
  })
  draw(function() grDevices::png(paste0(stem, ".png"), width = width, height = height,
    units = "in", res = cfg$plots$dpi, bg = "white", type = if (capabilities("cairo")) "cairo" else getOption("bitmapType")))
  if (!png_has_iend(paste0(stem, ".png"))) abort("Incomplete PNG export: ", stem, ".png")
}
png_has_iend <- function(file) {
  size <- file.info(file)$size
  if (!is.finite(size) || size < 12L) return(FALSE)
  con <- file(file, "rb"); on.exit(close(con))
  seek(con, where = size - 12L, origin = "start")
  identical(readBin(con, "raw", 12L), as.raw(c(0, 0, 0, 0, 73, 69, 78, 68, 174, 66, 96, 130)))
}
empty_plot <- function(title, subtitle, cfg) {
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = subtitle, size = 4) +
    ggplot2::labs(title = title) + academic_theme(cfg) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                   axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
}
circle_positions <- function(nodes, layers = TRUE) {
  result <- nodes; result$x <- result$y <- 0
  groups <- if (layers) c("inner", "middle", "outer") else "all"
  radii <- if (layers) c(inner = 1.0, middle = 2.2, outer = 3.6) else c(all = 1)
  for (group in groups) {
    which_nodes <- if (layers) which(nodes$layer == group) else seq_len(nrow(nodes))
    if (!length(which_nodes)) next
    which_nodes <- which_nodes[order(-nodes$BC_normalized[which_nodes], nodes$gene_symbol[which_nodes], nodes$node[which_nodes], method = "radix")]
    angles <- seq(0, 2 * pi, length.out = length(which_nodes) + 1L)[-1L] + pi / 2
    result$x[which_nodes] <- radii[group] * cos(angles)
    result$y[which_nodes] <- radii[group] * sin(angles)
  }
  result
}
network_plot <- function(nodes, edges, cfg, title, subtitle, label_hubs_only = TRUE, layers = TRUE) {
  require_packages(c("ggplot2", "ggrepel"))
  position <- circle_positions(nodes, layers)
  segment <- data.frame(x = position$x[match(edges$source, position$node)],
    y = position$y[match(edges$source, position$node)],
    xend = position$x[match(edges$target, position$node)],
    yend = position$y[match(edges$target, position$node)])
  labelled <- if (label_hubs_only) position[position$is_hub, , drop = FALSE] else position
  lim <- max(abs(position$logFC), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1
  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = segment, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), colour = "#7E8D99", alpha = if (layers) 0.22 else 0.6, linewidth = if (layers) 0.2 else 0.75) +
    ggplot2::geom_point(data = position, ggplot2::aes(x = x, y = y, fill = logFC, size = Degree), shape = 21, colour = "#303030", stroke = 0.2) +
    ggplot2::scale_fill_gradient2(low = "#4575B4", mid = "white", high = "#D73027", midpoint = 0, limits = c(-lim, lim), na.value = "#BDBDBD", name = "log2FC\nARMS - ERMS") +
    ggplot2::scale_size_continuous(range = if (layers) c(1.2, 4.8) else c(5, 11),
      breaks = function(limits) unique(round(pretty(limits, n = 4))), name = "Degree") +
    ggrepel::geom_text_repel(data = labelled, ggplot2::aes(x = x, y = y, label = gene_symbol), seed = cfg$seed, max.overlaps = Inf, min.segment.length = 0, box.padding = 0.45, fontface = "bold", family = cfg$plots$family, size = 3.7) +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::coord_equal(xlim = if (layers) c(-4.2, 4.2) else c(-1.35, 1.35),
                        ylim = if (layers) c(-4.2, 4.2) else c(-1.35, 1.35), clip = "off") +
    academic_theme(cfg) + ggplot2::theme(axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
  list(plot = p, positions = position)
}
plot_networks <- function(analysis, cfg, outdir) {
  mode <- if (cfg$layers$mode == "import") "Imported original BC layers" else "New reconstruction by BC rank"
  counts <- table(factor(analysis$nodes$layer, levels = c("inner", "middle", "outer")))
  main <- network_plot(analysis$nodes, analysis$edges, cfg,
    sprintf("STRING association network (%d nodes)", nrow(analysis$nodes)),
    sprintf("%s: inner %d, middle %d, outer %d", mode, counts[1], counts[2], counts[3]))
  hub <- network_plot(analysis$hubs, analysis$hub_edges, cfg,
    sprintf("MCC Top%d induced subnetwork", nrow(analysis$hubs)),
    sprintf("%d retained direct edges; full-graph metrics", nrow(analysis$hub_edges)), FALSE, FALSE)
  save_plot(main$plot, file.path(outdir, "STRING_PPI_BC_layers"), cfg, 11, 10)
  save_plot(hub$plot, file.path(outdir, "Hub8_induced_network"), cfg, 8.5, 7.5)
  write_csv(main$positions, file.path(outdir, "STRING_network_plot_coordinates.csv"))
  write_csv(hub$positions, file.path(outdir, "Hub8_plot_coordinates.csv"))
  metrics <- analysis$hubs
  long <- rbind(data.frame(gene = metrics$gene_symbol, metric = "MCC", value = metrics$MCC),
                data.frame(gene = metrics$gene_symbol, metric = "Betweenness (normalized)", value = metrics$BC_normalized),
                data.frame(gene = metrics$gene_symbol, metric = "Degree", value = metrics$Degree))
  long$gene <- factor(long$gene, levels = rev(metrics$gene_symbol))
  long$metric <- factor(long$metric, levels = c("MCC", "Betweenness (normalized)", "Degree"))
  p <- ggplot2::ggplot(long, ggplot2::aes(value, gene)) + ggplot2::geom_col(fill = "#3C708F", width = 0.7) +
    ggplot2::facet_wrap(~metric, scales = "free_x", nrow = 1) +
    ggplot2::labs(x = NULL, y = NULL, title = "Full-graph topology of MCC-selected hubs") + academic_theme(cfg)
  save_plot(p, file.path(outdir, "Hub8_MCC_BC_Degree"), cfg, 11, 5.8)
}

ratio_numeric <- function(x) {
  vapply(strsplit(as.character(x), "/", fixed = TRUE), function(parts) {
    if (length(parts) != 2L) return(NA_real_)
    values <- suppressWarnings(as.numeric(parts))
    if (anyNA(values) || values[2] <= 0) return(NA_real_)
    values[1] / values[2]
  }, numeric(1))
}
pick_top_terms <- function(df, n) {
  if (!nrow(df)) return(df)
  df$GeneRatio_num <- ratio_numeric(df$GeneRatio)
  df <- df[order(df$p.adjust, -df$Count, -df$GeneRatio_num, df$ID, method = "radix"), , drop = FALSE]
  # Match the uploaded script's display-only de-duplication of descriptions.
  # All IDs remain in the unfiltered statistical tables.
  df <- df[!duplicated(df$Description), , drop = FALSE]
  head(df, n)
}
wrap_labels <- function(x, width = 42L) vapply(x, function(label) paste(strwrap(label, width = width), collapse = "\n"), character(1))
plot_hub_enrichment <- function(top, cfg, outdir, subtitle) {
  require_packages("ggplot2")
  title <- sprintf("GO and KEGG annotation of MCC Top%d hubs", cfg$ranking$top_n)
  if (!nrow(top)) {
    p <- empty_plot(title, "No terms meet the declared exploratory cutoffs", cfg)
  } else {
    top$GeneRatio_num <- ratio_numeric(top$GeneRatio)
    category <- cfg$enrichment$collections
    top$Category <- factor(top$Category, levels = category)
    top$key <- paste(top$Category, top$ID, sep = "::")
    top <- top[order(top$Category, top$GeneRatio_num, top$ID), , drop = FALSE]
    top$key <- factor(top$key, levels = unique(top$key))
    labels <- stats::setNames(wrap_labels(top$Description), as.character(top$key))
    p <- ggplot2::ggplot(top, ggplot2::aes(GeneRatio_num, key, size = Count, colour = p.adjust)) +
      ggplot2::geom_point(alpha = 0.95) +
      ggplot2::facet_grid(Category ~ ., scales = "free_y", space = "free_y", drop = TRUE) +
      ggplot2::scale_y_discrete(labels = labels) +
      ggplot2::scale_colour_gradient(low = "#D73027", high = "#4575B4", name = "BH-adjusted P") +
      ggplot2::scale_size_continuous(range = c(3.5, 9),
        breaks = function(limits) unique(round(pretty(limits, n = 4))), name = "Count") +
      ggplot2::labs(x = "GeneRatio", y = NULL, title = title, subtitle = subtitle) + academic_theme(cfg)
  }
  save_plot(p, file.path(outdir, "Hub8_GO_BP_MF_KEGG_top5"), cfg, 11.2,
             max(4.8, min(10.5, 2.5 + 0.5 * nrow(top))))
  invisible(p)
}

#!/usr/bin/env Rscript
args_full <- commandArgs(FALSE)
script_file <- sub("^--file=", "", args_full[grepl("^--file=", args_full)][1L])
if (is.na(script_file)) stop("Run with Rscript run_pipeline.R.", call. = FALSE)
root <- dirname(normalizePath(script_file, mustWork = TRUE))
for (file in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) sys.source(file, envir = globalenv())
opt <- parse_args(commandArgs(TRUE)); cfg <- read_config(opt$config, root)
if (!opt$stage %in% c("prepare", "network", "all")) abort("Stage must be prepare, network or all.")
inputs <- vapply(c(list(opt$config), cfg$input[c("deg_file", "edges_file", "node_map_file")],
                   cfg$ranking["mcc_file"], cfg$layers["file"], cfg$enrichment["mapping_file"]),
                   function(x) resolve_path(x %||% "", root) %||% "", character(1))
run_guarded(cfg, root, opt$stage, inputs, function(out) {
  deg <- read_degs(cfg, root, file.path(out, "inputs"))
  if (opt$stage == "prepare") return(invisible(NULL))
  network <- build_network(deg, cfg, root, file.path(out, "network"))
  analysis <- analyze_topology(network, cfg, root, file.path(out, "network"))
  plot_networks(analysis, cfg, file.path(out, "figures"))
  if (opt$stage == "all") run_hub_enrichment(
    unique(analysis$nodes$gene_symbol), analysis$hubs$gene_symbol, cfg, root,
    file.path(out, "enrichment"), sprintf("Background: %d nodes / %d unique symbols", nrow(analysis$nodes), length(unique(analysis$nodes$gene_symbol))))
})

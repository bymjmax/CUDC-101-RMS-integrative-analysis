#!/usr/bin/env Rscript
path <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1L])
root <- dirname(dirname(normalizePath(path, mustWork = TRUE)))
for (file in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) sys.source(file, envir = globalenv())
opt <- parse_args(commandArgs(TRUE), default_config = "config/historical_252.R")
cfg <- read_config(opt$config, root)
if (is.null(cfg$historical)) abort("This entry point requires a historical background and reported hub set.")
file <- resolve_path(cfg$historical$background_file, root)
run_guarded(cfg, root, "historical_annotation", c(file, resolve_path(opt$config, root)), function(out) {
  background_df <- read_table(file)
  column <- find_column(background_df, c("gene_symbol", "Gene", "SYMBOL"))
  background <- sort(unique(trimws(as.character(background_df[[column]]))), method = "radix")
  check_expected(length(background), cfg$historical$expected_background_symbols, "Historical unique background symbols")
  writeLines("Reported eight-name list from the uploaded script. MCC/BC were NOT recomputed in this annotation-only run.", file.path(out, "hub_selection_provenance.txt"))
  run_hub_enrichment(background, cfg$historical$reported_hubs, cfg, root, out,
                     sprintf("Historical background: %d unique symbols", length(background)))
})

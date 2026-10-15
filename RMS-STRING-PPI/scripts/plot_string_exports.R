#!/usr/bin/env Rscript
path <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1L])
root <- dirname(dirname(normalizePath(path, mustWork = TRUE)))
for (file in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) sys.source(file, envir = globalenv())
opt <- parse_args(commandArgs(TRUE), default_config = "config/string_export_plots.R")
cfg <- read_config(opt$config, root)
if (is.null(cfg$string_exports)) abort("Config must declare original STRING enrichment exports.")
inputs <- vapply(cfg$string_exports$files, resolve_path, character(1), root = root)
run_guarded(cfg, root, "STRING_export_plots", c(inputs, resolve_path(opt$config, root)), function(out) plot_string_exports(cfg, root, out))

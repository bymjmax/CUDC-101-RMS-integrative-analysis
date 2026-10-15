source("config/config.R", local = TRUE)
# Plot original STRING enrichment exports without recalculating FDR. Unknown
# original backgrounds remain unknown. No keywords preselect the top terms.
config$string_exports <- list(
  files = c(GO_BP = "data/46nodes/enrichment.Process.tsv",
            KEGG = "data/46nodes/enrichment.KEGG.tsv",
            Reactome = "data/46nodes/enrichment.RCTM.tsv"),
  scope_label = "STRING export of the historical core network",
  background_description = "NOT RECORDED: supply actual STRING enrichment background",
  bh_cutoff = 0.05, top_n = 6L
)
config$output_dir <- "results_STRING_exports"

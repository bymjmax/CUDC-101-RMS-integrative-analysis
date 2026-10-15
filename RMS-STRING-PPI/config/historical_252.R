source("config/config.R", local = TRUE)
# Reproduce ONLY the uploaded 2026-03-12 hub-annotation branch. A real
# background table is required. Its existence is not inferred from a filename.
config$historical <- list(
  background_file = "data/STRING_background_genes_unique.csv",
  expected_background_symbols = 252L,
  reported_hubs = c("CDH2", "CCN2", "FGF8", "ERBB2", "SPP1", "PTEN", "FGFR2", "RUNX2")
)
config$output_dir <- "results_historical_252"

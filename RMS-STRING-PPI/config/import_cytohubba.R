source("config/config.R", local = TRUE)
# Export ALL nodes' MCC scores from the same Cytoscape graph, not just a
# screenshot or an eight-name list. These paths need your original exports.
config$ranking$mcc_source <- "import"
config$ranking$mcc_file <- "data/cytoHubba_MCC_all_nodes.csv"
# If its identifier column differs, set it explicitly; name/shared name/node
# are recognized exactly. Import rank, when present, resolves an MCC tie only
# if the full table has unique ranks consistent with descending MCC.
config$layers$mode <- "import"
config$layers$file <- "data/original_BC_layers.csv"

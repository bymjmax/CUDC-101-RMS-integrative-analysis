#!/usr/bin/env Rscript
# Explicit NEW download from a pinned STRING version. Never called by the
# offline main pipeline and never claimed to reproduce an unknown old export.
path <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1L])
root <- dirname(dirname(normalizePath(path, mustWork = TRUE)))
for (file in sort(list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))) sys.source(file, envir = globalenv())
opt <- parse_args(commandArgs(TRUE)); cfg <- read_config(opt$config, root)
api <- cfg$api
if (is.null(api) || is.na(api$version) || !grepl("^[0-9]+\\.[0-9]+$", api$version)) abort("Set api$version explicitly, e.g. the chosen documented STRING release. Historical version is unknown.")
if (is.na(api$network_type) || !api$network_type %in% c("functional", "physical")) abort("Choose api$network_type explicitly. This undirected pipeline does not accept regulatory networks.")
if (api$add_nodes != 0L) abort("This DEG-network downloader requires add_nodes = 0; use a separately declared expansion analysis for extra interactors.")
require_packages("httr")
base <- paste0("https://version-", gsub("\\.", "-", api$version), ".string-db.org/api/tsv/")
run_guarded(cfg, root, "NEW_STRING_download", c(resolve_path(cfg$input$deg_file, root), resolve_path(opt$config, root)), function(out) {
  deg <- read_degs(cfg, root, file.path(out, "inputs"))
  if (nrow(deg) < 2L) abort("At least two genes are required; STRING single-gene queries may expand automatically.")
  request <- function(method, body = NULL) {
    url <- paste0(base, method)
    response <- if (is.null(body)) httr::GET(url, httr::timeout(120)) else httr::POST(url, body = body, encode = "form", httr::timeout(120))
    httr::stop_for_status(response)
    text <- httr::content(response, as = "text", encoding = "UTF-8")
    file <- file.path(out, paste0(method, ".tsv"))
    writeLines(text, file, useBytes = TRUE)
    Sys.sleep(1) # STRING's required interval between requests.
    read_table(file)
  }
  version <- request("version")
  mapping <- request("get_string_ids", list(identifiers = paste(deg$gene_symbol, collapse = "\r"), species = api$species_taxid,
                                            echo_query = 1, caller_identity = api$caller_identity))
  query <- find_column(mapping, "queryItem")
  node <- find_column(mapping, "stringId")
  preferred <- find_column(mapping, "preferredName")
  canonical <- unique(data.frame(node = as.character(mapping[[node]]), gene_symbol = as.character(mapping[[query]]), preferred_name = as.character(mapping[[preferred]])))
  write_csv(canonical, file.path(out, "string_node_map.csv"))
  write_table(data.frame(gene_symbol = setdiff(deg$gene_symbol, canonical$gene_symbol)), file.path(out, "STRING_unmapped_queries.tsv"))
  if (anyDuplicated(canonical$node)) abort("Multiple DEG queries map to one STRING protein; review the raw mapping before selecting a canonical label.")
  if (nrow(canonical) < 2L) abort("Fewer than two STRING proteins mapped.")
  settings <- list(pinned_url = base, reported_version = version, selected_version = api$version,
    species = api$species_taxid, network_type = api$network_type, add_nodes = 0L,
    required_score = as.integer(round(cfg$network$min_confidence * 1000)),
    status = "NEW_REANALYSIS_NOT_HISTORICAL_EXPORT")
  saveRDS(settings, file.path(out, "STRING_download_provenance.rds"))
  dput(settings, file.path(out, "STRING_download_provenance.txt"))
  request("network", list(identifiers = paste(canonical$node, collapse = "\r"), species = api$species_taxid,
                          required_score = settings$required_score, network_type = api$network_type,
                          add_nodes = 0, caller_identity = api$caller_identity))
  message("Set input$edges_file to this run's network.tsv and input$node_map_file to string_node_map.csv. Record the selected version/type as new-analysis provenance.")
})

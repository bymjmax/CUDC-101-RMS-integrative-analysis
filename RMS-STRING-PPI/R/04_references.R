# Frozen human SYMBOL, GOALL and KEGG snapshots. Compatible with the companion
# RMS-bulk-transcriptomics schema; no statistical result is used as annotation.

reference_metadata <- function(type, packages = character(), source = NULL) {
  versions <- if (length(packages)) stats::setNames(vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)), packages) else character()
  list(schema_version = 1L, type = type, created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
        source = source, package_versions = versions)
}

load_reference <- function(file, type) {
  obj <- readRDS(file)
  if (!is.list(obj) || !identical(obj$metadata$schema_version, 1L) || !identical(obj$metadata$type, type)) {
    abort("Reference cache has an incompatible schema: ", file)
  }
  obj
}

get_symbol_reference <- function(cfg, root, alias = FALSE) {
  directory <- resolve_path(cfg$enrichment$reference_dir, root)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  type <- if (alias) "symbol_alias_mapping" else "symbol_mapping"
  file <- file.path(directory, paste0(type, ".rds"))
  if (file.exists(file)) return(load_reference(file, type))
  require_packages(c("org.Hs.eg.db", "AnnotationDbi"))
  db <- org.Hs.eg.db::org.Hs.eg.db
  keytype <- if (alias) "ALIAS" else "SYMBOL"
  keys <- AnnotationDbi::keys(db, keytype = keytype)
  values <- AnnotationDbi::select(db, keys = keys, columns = c("SYMBOL", "ENTREZID"), keytype = keytype)
  values$query <- as.character(values[[keytype]])
  values$SYMBOL <- as.character(values$SYMBOL)
  values$ENTREZID <- as.character(values$ENTREZID)
  values <- unique(values[!is.na(values$ENTREZID) & !is.na(values$query), c("query", "SYMBOL", "ENTREZID")])
  obj <- list(mapping = values, metadata = reference_metadata(type, c("org.Hs.eg.db", "AnnotationDbi")))
  saveRDS(obj, file)
  obj
}


get_go_reference <- function(cfg, root) {
  file <- file.path(resolve_path(cfg$enrichment$reference_dir, root), "GO_annotations.rds")
  if (file.exists(file)) return(load_reference(file, "GO_annotations"))
  require_packages(c("org.Hs.eg.db", "GO.db", "AnnotationDbi"))
  db <- org.Hs.eg.db::org.Hs.eg.db
  records <- AnnotationDbi::select(db, keys = AnnotationDbi::keys(db, keytype = "ENTREZID"),
                                   keytype = "ENTREZID", columns = c("GOALL", "ONTOLOGYALL"))
  records <- unique(data.frame(gene = as.character(records$ENTREZID),
                                term = as.character(records$GOALL),
                                ontology = as.character(records$ONTOLOGYALL)))
  records <- records[!is.na(records$term) & !is.na(records$ontology), , drop = FALSE]
  term_ids <- unique(records$term)
  known <- intersect(term_ids, AnnotationDbi::keys(GO.db::GO.db, keytype = "GOID"))
  term_names <- AnnotationDbi::select(GO.db::GO.db, keys = known, keytype = "GOID", columns = "TERM")
  names(term_names) <- c("term", "name")
  obj <- list(
    sets = stats::setNames(lapply(c("BP", "CC", "MF"), function(ontology) {
      list(term2gene = unique(records[records$ontology == ontology, c("term", "gene")]), term2name = term_names)
    }), paste0("GO_", c("BP", "CC", "MF"))),
    metadata = reference_metadata("GO_annotations", c("org.Hs.eg.db", "GO.db", "AnnotationDbi"), "GOALL/ONTOLOGYALL, human OrgDb")
  )
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file)
  obj
}

get_kegg_reference <- function(cfg, root) {
  file <- file.path(resolve_path(cfg$enrichment$reference_dir, root), "KEGG_hsa_annotations.rds")
  if (file.exists(file)) return(load_reference(file, "KEGG_annotations"))
  if (!cfg$enrichment$allow_kegg_download) abort("KEGG snapshot absent and downloads disabled. Supply a previously generated KEGG_hsa_annotations.rds or allow one reference download.")
  require_packages("KEGGREST")
  message("Obtaining human KEGG annotations for a dated local reference snapshot.")
  links <- tryCatch(KEGGREST::keggLink("pathway", "hsa"), error = function(e) abort("KEGG annotation download failed: ", conditionMessage(e), ". No substitute pathways were generated."))
  descriptions <- tryCatch(KEGGREST::keggList("pathway", "hsa"), error = function(e) abort("KEGG pathway-name download failed: ", conditionMessage(e)))
  term2gene <- unique(data.frame(term = sub("^path:", "", unname(links)), gene = sub("^hsa:", "", names(links))))
  term2name <- data.frame(term = sub("^path:", "", names(descriptions)),
                           name = sub(" - Homo sapiens \\(human\\)$", "", unname(descriptions)))
  if (!nrow(term2gene) || !nrow(term2name)) abort("KEGG returned empty annotations.")
  obj <- list(term2gene = term2gene, term2name = term2name,
                metadata = reference_metadata("KEGG_annotations", "KEGGREST", "KEGG REST: link/pathway/hsa; list/pathway/hsa"))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file)
  obj
}

get_collection_reference <- function(collection, cfg, root) {
  if (collection == "KEGG") return(get_kegg_reference(cfg, root))
  ref <- get_go_reference(cfg, root)
  sets <- ref$sets[[collection]]
  if (is.null(sets)) abort("Unknown GO collection: ", collection)
  c(sets, list(metadata = ref$metadata))
}


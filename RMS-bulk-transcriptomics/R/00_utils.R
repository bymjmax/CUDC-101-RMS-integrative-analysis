# Shared utilities; importing this file does not perform analysis or installation.
`%||%` <- function(x, y) if (is.null(x)) y else x

abort <- function(...) stop(..., call. = FALSE)

require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) abort(
    "Missing packages: ", paste(missing, collapse = ", "),
    ". Run Rscript scripts/install_dependencies.R first."
  )
}

resolve_path <- function(path, root) {
  if (is.null(path) || identical(path, "")) return(NULL)
  if (grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", path)) return(path)
  file.path(root, path)
}

write_table <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE,
                     na = "NA", fileEncoding = "UTF-8")
}

write_csv <- function(x, file, row.names = FALSE) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, file, row.names = row.names, fileEncoding = "UTF-8", na = "NA")
}

read_table <- function(file, sheet = 1) {
  if (is.null(file) || !file.exists(file)) abort("Input file not found: ", file %||% "NULL")
  ext <- tolower(tools::file_ext(file))
  if (ext %in% c("xlsx", "xls")) {
    require_packages("readxl")
    return(as.data.frame(readxl::read_excel(file, sheet = sheet), check.names = FALSE))
  }
  require_packages("data.table")
  data.table::fread(file, data.table = FALSE, check.names = FALSE,
                   na.strings = c("NA", "NaN", ""), encoding = "UTF-8")
}

numeric_column <- function(x, name) {
  raw <- as.character(x)
  value <- suppressWarnings(as.numeric(raw))
  bad <- !is.na(x) & nzchar(trimws(raw)) & is.na(value)
  if (any(bad)) abort("Non-numeric values in ", name, ": ", paste(head(unique(raw[bad]), 5), collapse = ", "))
  value
}

find_column <- function(df, candidates, required = TRUE) {
  # Exact names (case-insensitive) only. No fuzzy matching to a different field.
  names_lower <- tolower(trimws(names(df)))
  for (candidate in candidates) {
    hit <- which(names_lower == tolower(candidate))
    if (length(hit) > 1) abort("Ambiguous column name: ", candidate)
    if (length(hit) == 1) return(names(df)[hit])
  }
  if (required) abort("Required column absent. Expected one of: ", paste(candidates, collapse = ", "))
  NULL
}

clean_gene_name <- function(x) {
  # Preserve biological punctuation: ERVW-1, HLA-DRA, etc. Do not strip it.
  x <- trimws(as.character(x))
  x <- sub("[[:space:]]+\\([0-9]+\\)$", "", x)
  sub("\\.\\.[0-9]+\\.*$", "", x) # DepMap make.names: TSPAN6..7105.
}

validate_config <- function(cfg) {
  if (!is.list(cfg)) abort("config must be a list.")
  needed <- c("input", "de", "plots", "heatmap", "enrichment", "modules")
  if (!all(needed %in% names(cfg))) abort("Incomplete configuration.")
  if (!cfg$input$mode %in% c("precomputed", "limma")) abort("Invalid input$mode.")
  if (!all(cfg$modules %in% c("de", "heatmap", "go", "kegg", "gsea"))) abort("Unknown module.")
  if (!all(c("de") %in% cfg$modules)) abort("The de module is required to establish the tested gene universe.")
  if (!cfg$de$p_cutoff > 0 || cfg$de$p_cutoff > 1 || cfg$de$abs_logfc_cutoff < 0) abort("Invalid DEG cutoffs.")
  if (!cfg$de$count_action %in% c("stop", "warn")) abort("Invalid count_action.")
  if (!cfg$input$logfc_direction %in% c("ARMS_minus_ERMS", "ERMS_minus_ARMS")) abort("Specify the contrast direction explicitly.")
  if (!cfg$input$heatmap_cohort_relation %in% c("same_as_DE", "external_visualization")) abort("Invalid heatmap_cohort_relation.")
  if (!cfg$input$expression_scale %in% c("log2_tpm_plus1", "tpm")) abort("Only declared log2(TPM+1) or TPM input is supported here.")
  if (!cfg$input$expression_orientation %in% c("auto", "genes_by_samples", "samples_by_genes")) abort("Invalid expression orientation.")
  if (!cfg$input$duplicate_symbol_policy %in% c("error", "best_p")) abort("Invalid duplicate_symbol_policy.")
  if (!cfg$input$duplicate_expression_genes %in% c("error", "mean")) abort("Invalid duplicate_expression_genes.")
  if (!cfg$heatmap$rank_by %in% c("abs_logfc", "pvalue")) abort("Invalid TOP50 ranking.")
  if (!cfg$heatmap$selection %in% c("strict", "available")) abort("Invalid TOP50 selection.")
  if (cfg$heatmap$n < 1 || cfg$heatmap$z_limit <= 0) abort("Invalid heatmap parameters.")
  en <- cfg$enrichment
  if (!all(en$go_ontologies %in% c("BP", "CC", "MF"))) abort("Invalid GO ontology.")
  if (!all(en$ora_groups %in% c("All_DEGs", "ARMS_high", "ERMS_high"))) abort("Invalid ORA group.")
  if (!all(en$gsea_collections %in% c("GO_BP", "GO_CC", "GO_MF", "KEGG"))) abort("Invalid GSEA collection.")
  if (!en$gsea_rank_statistic %in% c("logFC", "t")) abort("Invalid GSEA rank statistic.")
  if (!en$gsea_method %in% c("multilevel", "simple")) abort("Invalid GSEA method.")
  if (en$gsea_min_size > en$gsea_max_size || en$ora_min_size > en$ora_max_size) abort("Invalid gene-set size range.")
  if (en$gsea_fdr_cutoff <= 0 || en$gsea_fdr_cutoff > 1) abort("Invalid GSEA FDR cutoff.")
  invisible(cfg)
}

manifest_files <- function(files, destination) {
  files <- unique(files[!is.na(files) & nzchar(files)])
  files <- files[file.exists(files)]
  manifest <- data.frame(
    path = normalizePath(files, winslash = "/", mustWork = TRUE),
    size_bytes = unname(file.info(files)$size),
    md5 = unname(tools::md5sum(files)), stringsAsFactors = FALSE
  )
  write_table(manifest, destination)
  invisible(manifest)
}

capture_environment <- function(outdir) {
  writeLines(capture.output(utils::sessionInfo()), file.path(outdir, "sessionInfo.txt"))
  ip <- utils::installed.packages()
  write_table(as.data.frame(ip[, c("Package", "Version", "Built", "LibPath"), drop = FALSE]),
              file.path(outdir, "installed_packages.tsv"))
}

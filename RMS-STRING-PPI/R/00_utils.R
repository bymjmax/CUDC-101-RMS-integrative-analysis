`%||%` <- function(x, y) if (is.null(x)) y else x
abort <- function(...) stop(..., call. = FALSE)

require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) abort("Missing packages: ", paste(missing, collapse = ", "),
                             ". Run Rscript scripts/install_dependencies.R.")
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
write_csv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}
read_table <- function(file) {
  if (is.null(file) || !file.exists(file)) abort("Input file not found: ", file %||% "NULL")
  require_packages("data.table")
  data.table::fread(file, data.table = FALSE, check.names = FALSE,
                    encoding = "UTF-8", na.strings = c("NA", "NaN", ""))
}
normalized_names <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_|_$", "", x)
}
find_column <- function(df, candidates, explicit = NULL, required = TRUE) {
  if (!is.null(explicit)) {
    if (!explicit %in% names(df)) abort("Explicit column not found: ", explicit)
    return(explicit)
  }
  nms <- normalized_names(names(df))
  for (candidate in normalized_names(candidates)) {
    hit <- which(nms == candidate)
    if (length(hit) > 1) abort("Ambiguous normalized column: ", candidate)
    if (length(hit) == 1) return(names(df)[hit])
  }
  if (required) abort("Required column absent. Expected: ", paste(candidates, collapse = ", "))
  NULL
}
numeric_column <- function(x, name) {
  raw <- trimws(as.character(x)); value <- suppressWarnings(as.numeric(raw))
  bad <- !is.na(x) & nzchar(raw) & is.na(value)
  if (any(bad)) abort("Non-numeric ", name, ": ", paste(head(unique(raw[bad]), 4), collapse = ", "))
  value
}
check_expected <- function(actual, expected, label) {
  if (!is.null(expected) && !is.na(expected) && actual != expected)
    abort(label, " = ", actual, "; historical expectation = ", expected,
          ". Audit real inputs; counts are never forced.")
}
validate_config <- function(cfg) {
  if (!is.list(cfg) || !all(c("input", "de", "network", "ranking", "layers", "enrichment") %in% names(cfg))) abort("Incomplete config.")
  if (!cfg$input$deg_mode %in% c("DEG_table", "all_gene_table")) abort("Invalid deg_mode.")
  if (!cfg$input$logfc_direction %in% c("ARMS_minus_ERMS", "ERMS_minus_ARMS")) abort("Specify the logFC contrast.")
  if (!cfg$network$isolate_policy %in% c("connected_only", "retain_mapped")) abort("Invalid isolate policy.")
  if (!is.numeric(cfg$network$min_confidence) || cfg$network$min_confidence < 0 || cfg$network$min_confidence > 1) abort("Invalid STRING confidence threshold.")
  if (!cfg$ranking$mcc_source %in% c("compute", "import")) abort("Invalid MCC source.")
  if (!cfg$ranking$boundary_ties %in% c("stop", "lexical")) abort("Invalid MCC boundary-tie policy.")
  if (!cfg$layers$mode %in% c("rank_count", "import")) abort("Invalid BC layer mode.")
  if (cfg$layers$inner_n < 1 || cfg$layers$inner_middle_n < cfg$layers$inner_n) abort("Invalid layer counts.")
  en <- cfg$enrichment
  if (!all(en$collections %in% c("GO_BP", "GO_MF", "GO_CC", "KEGG"))) abort("Unsupported ORA collection.")
  if (!en$ambiguous_mapping %in% c("error", "expand")) abort("Invalid annotation ambiguity policy.")
  for (value in c(en$raw_p_cutoff, en$bh_cutoff, en$q_cutoff))
    if (!is.finite(value) || value <= 0 || value > 1) abort("Invalid enrichment cutoff.")
  if (en$min_size < 1 || en$max_size < en$min_size) abort("Invalid gene-set size range.")
  invisible(cfg)
}
read_config <- function(path, root) {
  env <- new.env(parent = baseenv())
  # Source child configs from the repo root, including their relative source().
  previous <- getwd(); on.exit(setwd(previous)); setwd(root)
  sys.source(resolve_path(path, root), envir = env)
  if (!exists("config", envir = env, inherits = FALSE)) abort("Config must define `config`.")
  validate_config(env$config)
  env$config
}
parse_args <- function(args, default_config = "config/config.R", default_stage = "all") {
  opt <- list(config = default_config, stage = default_stage)
  if (length(args) %% 2L) abort("Use --config FILE and optionally --stage prepare|network|all.")
  if (length(args)) for (i in seq(1L, length(args), by = 2L)) {
    key <- sub("^--", "", args[i])
    if (!key %in% names(opt)) abort("Unknown option: ", args[i])
    opt[[key]] <- args[i + 1L]
  }
  opt
}
manifest_files <- function(files, destination) {
  files <- unique(files[!is.na(files) & nzchar(files)])
  files <- files[file.exists(files) & !dir.exists(files)]
  df <- data.frame(path = normalizePath(files, winslash = "/", mustWork = TRUE),
                   size_bytes = unname(file.info(files)$size), md5 = unname(tools::md5sum(files)))
  write_table(df, destination)
  invisible(df)
}
start_run <- function(cfg, root, label) {
  base <- resolve_path(cfg$output_dir, root)
  dir.create(base, recursive = TRUE, showWarnings = FALSE)
  stamp <- format(Sys.time(), "%Y%m%dT%H%M%S", tz = "UTC")
  out <- file.path(base, paste0(stamp, "_", label))
  suffix <- 0L
  while (dir.exists(out)) { suffix <- suffix + 1L; out <- file.path(base, paste0(stamp, "_", label, "_", suffix)) }
  dir.create(out, recursive = TRUE)
  dput(cfg, file.path(out, "resolved_config.R"))
  write_table(data.frame(state = "STARTED", message = ""), file.path(out, "run_status.tsv"))
  out
}
finish_run <- function(out, state, message = "", inputs = character()) {
  # Entry points run in dedicated Rscript processes. Close any measurement
  # device left by grid before recording the final output hashes.
  grDevices::graphics.off()
  writeLines(capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))
  ip <- utils::installed.packages()
  write_table(as.data.frame(ip[, c("Package", "Version", "Built"), drop = FALSE]), file.path(out, "package_versions.tsv"))
  manifest_files(inputs, file.path(out, "input_md5.tsv"))
  write_table(data.frame(state = state, message = message), file.path(out, "run_status.tsv"))
  files <- list.files(out, recursive = TRUE, full.names = TRUE)
  manifest_files(files[basename(files) != "output_md5.tsv"], file.path(out, "output_md5.tsv"))
}
run_guarded <- function(cfg, root, label, inputs, work) {
  out <- start_run(cfg, root, label)
  tryCatch({
    work(out)
    refs <- list.files(resolve_path(cfg$enrichment$reference_dir, root), recursive = TRUE, full.names = TRUE)
    finish_run(out, "COMPLETED", inputs = c(inputs, refs))
    message("Completed: ", out)
  }, error = function(e) {
    finish_run(out, "FAILED", conditionMessage(e), inputs)
    message("Audit directory: ", out)
    stop(e)
  })
  invisible(out)
}

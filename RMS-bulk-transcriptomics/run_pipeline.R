#!/usr/bin/env Rscript
# Entry point. Run from any directory; all relative paths use this file's root.
repository_root <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE)) else getwd()
}

main <- function(args = commandArgs(trailingOnly = TRUE), root = repository_root()) {
  if ("--help" %in% args || "-h" %in% args) {
    cat("RMS bulk transcriptomics\nUsage: Rscript run_pipeline.R [--config config/config.R]\n\n",
        "Default input: analysis.par$DE[['ARMS.VS.ERMS']] (ALL genes).\n",
        "Strict DEG threshold: raw P < 0.01 and |log2FC| > 1.\n",
        "Real expression + sample metadata are required for TOP50.\n", sep = "")
    return(invisible(0L))
  }
  cfg_arg <- "config/config.R"
  if (length(args)) {
    if (length(args) != 2 || args[1] != "--config") stop("Expected --config PATH. Use --help.", call. = FALSE)
    cfg_arg <- args[2]
  }
  for (file in c("00_utils.R", "01_inputs.R", "02_differential.R", "03_plots.R", "04_heatmap.R", "05_enrichment.R")) {
    sys.source(file.path(root, "R", file), envir = environment())
  }
  env <- new.env(parent = baseenv())
  config_file <- resolve_path(cfg_arg, root)
  if (!file.exists(config_file)) abort("Configuration not found: ", config_file)
  sys.source(config_file, envir = env)
  if (!exists("config", envir = env, inherits = FALSE)) abort("Configuration file must define a list named config.")
  cfg <- env$config
  validate_config(cfg)
  options(stringsAsFactors = FALSE)
  set.seed(cfg$seed)
  label <- gsub("[^A-Za-z0-9_-]", "_", cfg$run_label)
  run_name <- paste0(format(Sys.time(), tz = "UTC", format = "%Y%m%dT%H%M%SZ"), "_", label)
  base_dir <- resolve_path(cfg$output_dir, root)
  outdir <- file.path(base_dir, run_name)
  suffix <- 1L
  while (dir.exists(outdir)) {
    outdir <- file.path(base_dir, paste0(run_name, "_", suffix))
    suffix <- suffix + 1L
  }
  audit <- file.path(outdir, "00_audit")
  dir.create(audit, recursive = TRUE, showWarnings = FALSE)
  cfg$resolved_repository_root <- normalizePath(root, winslash = "/")
  saveRDS(cfg, file.path(audit, "config_used.rds"))
  dput(cfg, file = file.path(audit, "config_used.R"))
  cat("Results for this run: ", normalizePath(outdir, winslash = "/"), "\n", sep = "")
  log <- file(file.path(audit, "pipeline.log"), open = "wt", encoding = "UTF-8")
  sink(log, split = TRUE)
  sink(log, type = "message")
  status <- data.frame(stage = character(), status = character(), error = character(), finished_utc = character())
  sources <- config_file
  on.exit({
    write_table(status, file.path(audit, "pipeline_status.tsv"))
    capture_environment(audit)
    manifest_files(sources, file.path(audit, "input_manifest_md5.tsv"))
    code_files <- c(file.path(root, "run_pipeline.R"), list.files(file.path(root, "R"), full.names = TRUE, pattern = "\\.R$"))
    manifest_files(code_files, file.path(audit, "code_manifest_md5.tsv"))
    refs <- resolve_path(cfg$enrichment$reference_dir, root)
    if (dir.exists(refs)) manifest_files(list.files(refs, full.names = TRUE, pattern = "\\.rds$"), file.path(audit, "reference_manifest_md5.tsv"))
    sink(type = "message")
    sink()
    close(log)
  }, add = TRUE)
  run_stage <- function(name, fn) {
    cat("[", name, "]\n", sep = "")
    result <- tryCatch(list(ok = TRUE, value = fn(), error = ""), error = function(e) {
      message("ERROR in ", name, ": ", conditionMessage(e))
      list(ok = FALSE, value = NULL, error = conditionMessage(e))
    })
    status <<- rbind(status, data.frame(stage = name, status = if (result$ok) "completed" else "failed",
                                       error = result$error, finished_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)))
    write_table(status, file.path(audit, "pipeline_status.tsv"))
    result
  }

  needs_bundle <- is.null(cfg$input$de_table_file) ||
    (is.null(cfg$input$expression_file) && ("heatmap" %in% cfg$modules || cfg$input$mode == "limma"))
  bundle_result <- run_stage("analysis_bundle", function() {
    if (needs_bundle) read_analysis_bundle(cfg, root) else list(analysis = NULL, source = NULL)
  })
  if (!bundle_result$ok) return(invisible(1L))
  bundle <- bundle_result$value
  sources <- c(sources, bundle$source)

  sample_input <- NULL
  expression_input <- NULL
  obtain_expression <- function() {
    sm <- read_sample_metadata(cfg, root)
    ex <- read_expression(cfg, root, bundle, sm$metadata, audit)
    sources <<- c(sources, sm$source, ex$source)
    write_table(sm$metadata, file.path(audit, "input_sample_metadata.tsv"))
    write_table(data.frame(genes = nrow(ex$matrix), samples = ncol(ex$matrix), orientation = ex$orientation,
                            declared_input_scale = cfg$input$expression_scale,
                            analysis_scale = "log2(TPM+1)", cohort_relation = cfg$input$heatmap_cohort_relation),
                file.path(audit, "expression_input_summary.tsv"))
    list(metadata = sm$metadata, expression = ex$matrix)
  }
  if (cfg$input$mode == "limma") {
    expression_input <- run_stage("expression_input", obtain_expression)
    if (!expression_input$ok) return(invisible(1L))
  }
  de_stage <- run_stage("differential_results", function() {
    if (cfg$input$mode == "precomputed") {
      input <- read_de_input(cfg, root, bundle, audit)
      sources <<- c(sources, input$source)
      de <- input$de
    } else de <- fit_limma(expression_input$value$expression, expression_input$value$metadata, cfg, audit)
    de <- classify_de(de, cfg)
    export_de(de, cfg, file.path(outdir, "01_DEGs"))
    de
  })
  if (!de_stage$ok) return(invisible(1L))
  de <- de_stage$value
  # A DEG-only table is never silently accepted as an all-gene universe.
  if (all(de$is_DEG) && any(c("go", "kegg", "gsea") %in% cfg$modules)) {
    run_stage("full_gene_universe", function() abort("Every input row is a DEG. Supply the original ALL-GENE tested table for ORA background and GSEA."))
    return(invisible(1L))
  }
  run_stage("DEG_volcano_and_MA", function() plot_de(de, cfg, file.path(outdir, "02_DEG_figures"), audit))

  if ("heatmap" %in% cfg$modules) {
    if (is.null(expression_input)) expression_input <- run_stage("expression_input", obtain_expression)
    run_stage("TOP50", function() {
      if (!expression_input$ok) abort("TOP50 blocked by the expression/metadata input error; see expression_input stage.")
      plot_top50(de[de$is_DEG, , drop = FALSE], expression_input$value$expression,
                 expression_input$value$metadata, cfg, file.path(outdir, "03_TOP50"), audit)
    })
  }
  if (any(c("go", "kegg", "gsea") %in% cfg$modules)) {
    mapped <- run_stage("gene_ID_mapping", function() map_de_genes(de, cfg, root, audit))
    get_ref <- function(collection) {
      if (!mapped$ok) abort("Enrichment blocked by the mapping error.")
      ref <- get_collection_reference(collection, cfg, root)
      if (grepl("^GO_", collection) && !identical(
        mapped$value$metadata$package_versions[["org.Hs.eg.db"]], ref$metadata$package_versions[["org.Hs.eg.db"]]
      )) abort("SYMBOL mapping and GO snapshots use different OrgDb versions. Use a consistent reference directory.")
      ref
    }
    if ("go" %in% cfg$modules) for (ontology in cfg$enrichment$go_ontologies) {
      collection <- paste0("GO_", ontology)
      for (group in cfg$enrichment$ora_groups) {
        run_stage(paste0("ORA_", collection, "_", group), function() {
          reference <- get_ref(collection)
          run_ora(mapped$value, reference, collection, group, cfg, file.path(outdir, "04_GO"))
        })
      }
    }
    if ("kegg" %in% cfg$modules) for (group in cfg$enrichment$ora_groups) {
      run_stage(paste0("ORA_KEGG_", group), function() {
        reference <- get_ref("KEGG")
        run_ora(mapped$value, reference, "KEGG", group, cfg, file.path(outdir, "05_KEGG"))
      })
    }
    if ("gsea" %in% cfg$modules) {
      ranking <- run_stage("GSEA_all_gene_ranks", function() {
        if (!mapped$ok) abort("GSEA blocked by the mapping error.")
        build_gsea_ranks(mapped$value, cfg, file.path(outdir, "06_GSEA"))
      })
      for (collection in cfg$enrichment$gsea_collections) {
        run_stage(paste0("GSEA_", collection), function() {
          if (!ranking$ok) abort("GSEA blocked by the ranking error.")
          reference <- get_ref(collection)
          run_gsea(ranking$value, reference, collection, cfg, file.path(outdir, "06_GSEA"))
        })
      }
    }
  }
  failed <- status$stage[status$status == "failed"]
  cat("\n", if (length(failed)) "Incomplete run" else "Completed run", ": ", outdir, "\n", sep = "")
  if (length(failed)) cat("Failed stages: ", paste(failed, collapse = ", "), "\nSee 00_audit/pipeline.log and pipeline_status.tsv.\n", sep = "")
  invisible(if (length(failed)) 1L else 0L)
}

if (sys.nframe() == 0L) {
  code <- tryCatch(main(), error = function(e) { message(conditionMessage(e)); 1L })
  quit(save = "no", status = code)
}

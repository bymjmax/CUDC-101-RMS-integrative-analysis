# Reuse historic statistics by default; refitting is an explicit alternative.
classify_de <- function(de, cfg) {
  significant <- de$P.Value < cfg$de$p_cutoff & abs(de$logFC) > cfg$de$abs_logfc_cutoff
  de$direction <- ifelse(significant & de$logFC > 0, "ARMS_high",
                          ifelse(significant & de$logFC < 0, "ERMS_high", "Not_significant"))
  de$is_DEG <- significant
  de$negLog10P <- -log10(pmax(de$P.Value, .Machine$double.xmin))
  de <- de[order(de$P.Value, -abs(de$logFC), de$gene_symbol, method = "radix"), , drop = FALSE]
  rownames(de) <- NULL
  de
}

export_de <- function(de, cfg, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  deg <- de[de$is_DEG, , drop = FALSE]
  arms <- deg[deg$direction == "ARMS_high", , drop = FALSE]
  erms <- deg[deg$direction == "ERMS_high", , drop = FALSE]
  fdr_deg <- de[!is.na(de$adj.P.Val) & de$adj.P.Val < cfg$de$fdr_sensitivity_cutoff &
                 abs(de$logFC) > cfg$de$abs_logfc_cutoff, , drop = FALSE]
  write_csv(de, file.path(outdir, "ARMS_vs_ERMS_all_genes.csv"))
  write_csv(deg, file.path(outdir, "DEGs_primary.csv"))
  if (cfg$de$p_cutoff == 0.01 && cfg$de$abs_logfc_cutoff == 1) {
    write_csv(deg, file.path(outdir, "DEGs_rawP0.01_absLogFC_gt1.csv"))
  }
  # The historical filename is produced only when it is factually correct.
  if (nrow(deg) == 432L && cfg$de$p_cutoff == 0.01 && cfg$de$abs_logfc_cutoff == 1) {
    write_csv(deg, file.path(outdir, "432_DEGs_p0.01_logFC1.csv"))
  }
  write_csv(arms, file.path(outdir, "ARMS_high_DEGs.csv"))
  write_csv(erms, file.path(outdir, "ERMS_high_DEGs.csv"))
  write_csv(fdr_deg, file.path(outdir, "DEGs_FDR_sensitivity.csv"))
  writeLines(deg$gene_symbol, file.path(outdir, "STRING_input_DEGs.txt"))
  summary <- data.frame(
    metric = c("tested_valid_symbols", "raw_P_DEGs", "ARMS_high", "ERMS_high",
               "FDR_sensitivity_DEGs", "expected_raw_P_DEGs", "raw_P_cutoff", "abs_logFC_cutoff"),
    value = c(nrow(de), nrow(deg), nrow(arms), nrow(erms), nrow(fdr_deg),
              cfg$de$expected_n %||% NA, cfg$de$p_cutoff, cfg$de$abs_logfc_cutoff)
  )
  write_table(summary, file.path(outdir, "DEG_summary.tsv"))
  saveRDS(list(all_genes = de, DEGs = deg, ARMS_high = arms, ERMS_high = erms), file.path(outdir, "DE_results.rds"))
  message("Observed DEGs: ", nrow(deg), " (ARMS-high ", nrow(arms), "; ERMS-high ", nrow(erms), ").")
  expected <- cfg$de$expected_n
  if (!is.null(expected) && nrow(deg) != expected) {
    msg <- paste0("Observed ", nrow(deg), " DEGs; expected ", expected,
                  ". Actual tables and exclusions were saved. Check the original all-gene input, contrast, and duplicate policy; cutoffs were not changed.")
    if (cfg$de$count_action == "stop") abort(msg) else warning(msg, call. = FALSE)
  }
  if (!nrow(deg)) warning("No DEGs pass the configured strict thresholds.", call. = FALSE)
  invisible(deg)
}

fit_limma <- function(expression, meta, cfg, audit_dir) {
  require_packages("limma")
  if (!identical(colnames(expression), meta$sample_id)) abort("limma expression/metadata order mismatch.")
  design_data <- meta
  design_data$subtype <- factor(meta$subtype, levels = c("ERMS", "ARMS"))
  covariates <- cfg$de$limma_covariates
  if (!all(covariates %in% names(design_data))) abort("Configured limma covariates are missing from metadata.")
  for (name in covariates) {
    if (anyNA(design_data[[name]])) abort("Missing values in limma covariate: ", name)
    if (is.character(design_data[[name]])) design_data[[name]] <- factor(design_data[[name]])
  }
  formula <- stats::reformulate(c("subtype", covariates))
  design <- stats::model.matrix(formula, data = design_data)
  if (qr(design)$rank < ncol(design)) abort("Rank-deficient limma design, e.g. batch completely confounded with subtype.")
  if (nrow(design) <= ncol(design)) abort("limma design has no residual degrees of freedom.")
  write_table(data.frame(sample_id = meta$sample_id, design, check.names = FALSE), file.path(audit_dir, "limma_design.tsv"))
  valid <- apply(expression, 1, stats::sd) > 0
  write_table(data.frame(gene_symbol = rownames(expression)[!valid], reason = rep("zero_expression_variance", sum(!valid))),
              file.path(audit_dir, "limma_excluded_genes.tsv"))
  fit <- limma::lmFit(expression[valid, , drop = FALSE], design)
  fit <- limma::eBayes(fit, trend = cfg$de$limma_trend, robust = cfg$de$limma_robust)
  result <- limma::topTable(fit, coef = "subtypeARMS", number = Inf, sort.by = "none", adjust.method = "BH")
  result$ID <- rownames(result)
  result$Ave.ARMS <- rowMeans(expression[result$ID, meta$subtype == "ARMS", drop = FALSE])
  result$Ave.ERMS <- rowMeans(expression[result$ID, meta$subtype == "ERMS", drop = FALSE])
  saveRDS(fit, file.path(audit_dir, "limma_fit.rds"))
  # lmFit coefficient is already ARMS minus ERMS; never flip it based on the
  # historical input-table direction option.
  local_cfg <- cfg
  local_cfg$input$logfc_direction <- "ARMS_minus_ERMS"
  normalize_de(result, local_cfg, audit_dir)
}

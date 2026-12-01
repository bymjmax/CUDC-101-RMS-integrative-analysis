summarize_sensitivity <- function(models, out) {
  primary <- models$primary_malignant$results
  independent <- models$sensitivity_14_independent$results
  clinical <- models$sensitivity_clinical_ID_exact_only$results
  paired <- merge(primary[, .(gene, logFC_primary = logFC, FDR_primary = FDR,
                              DE_primary = DE_FDR05_absLog2FC1)],
                  independent[, .(gene, logFC_independent = logFC, FDR_independent = FDR,
                                  DE_independent = DE_FDR05_absLog2FC1)], by = "gene")
  paired[, same_direction := sign(logFC_primary) == sign(logFC_independent)]
  write_tsv(paired, out, "primary_vs_independent_sensitivity.tsv")
  matched_id <- merge(primary[, .(gene, logFC_primary = logFC, FDR_primary = FDR)],
                      clinical[, .(gene, logFC_ID_sensitivity = logFC, FDR_ID_sensitivity = FDR)],
                      by = "gene")
  write_tsv(matched_id, out, "primary_vs_clinical_ID_sensitivity.tsv")

  # The archived annotations cover genes tested in both the primary and independent fits.
  tab <- paired[, .(gene, primary_logFC = logFC_primary, primary_FDR = FDR_primary,
                    primary_DE = DE_primary, independent_logFC = logFC_independent,
                    independent_FDR = FDR_independent)]
  tab <- merge(tab, clinical[, .(gene, clinical_ID_logFC = logFC, clinical_ID_FDR = FDR)],
               by = "gene", all.x = TRUE)
  tab[, independent_DE_same_direction := independent_FDR < 0.05 & abs(independent_logFC) >= 1 &
        sign(independent_logFC) == sign(primary_logFC)]
  tab[, clinical_ID_DE_same_direction := clinical_ID_FDR < 0.05 & abs(clinical_ID_logFC) >= 1 &
        sign(clinical_ID_logFC) == sign(primary_logFC)]
  annotated <- tab[primary_DE == TRUE]
  supported <- annotated[independent_DE_same_direction == TRUE & clinical_ID_DE_same_direction == TRUE]
  write_tsv(annotated, out, "primary_DEG_sensitivity_annotations.tsv")
  write_tsv(supported, out, "DEGs_supported_by_both_sensitivities.tsv")
  metrics <- c(
    primary_DEGs = sum(primary$DE_FDR05_absLog2FC1),
    independent_sample_DEGs = sum(independent$DE_FDR05_absLog2FC1),
    primary_DE_tested_independent = nrow(annotated),
    primary_DE_same_direction_independent = sum(sign(annotated$primary_logFC) == sign(annotated$independent_logFC)),
    primary_DE_significant_same_direction_independent = sum(annotated$independent_DE_same_direction),
    primary_DE_supported_both_sensitivities = nrow(supported),
    logFC_spearman_primary_vs_independent = cor(tab$primary_logFC, tab$independent_logFC, method = "spearman")
  )
  write_tsv(data.table(metric = names(metrics), value = unname(metrics)), out, "sensitivity_consistency_summary.tsv")
  metrics
}

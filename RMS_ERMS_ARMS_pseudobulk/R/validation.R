validate_results <- function(pb, m, models, out) {
  checks <- c(
    cohort = nrow(m) == 18L && sum(m$subtype == "ERMS") == 12L &&
      sum(m$subtype == "ARMS") == 6L && uniqueN(m$donor_id) == 14L,
    strict_malignant_nuclei = sum(pb$malignant$cells$n_cells) == 111505,
    all_nuclei = sum(pb$all_cells$cells$n_cells) == 122791,
    independent_donors = nrow(models$sensitivity_14_independent$metadata) == 14L &&
      !anyDuplicated(models$sensitivity_14_independent$metadata$donor_id),
    exact_id_subset = setequal(models$sensitivity_clinical_ID_exact_only$metadata$sample_id,
                               setdiff(m$sample_id, "GSM5390473"))
  )
  for (name in names(models)) {
    z <- models[[name]]
    tab <- fread(file.path(out, paste0(name, "_all_tested.tsv")))
    flags <- c(
      finite = all(is.finite(tab$logFC)) && all(is.finite(tab$PValue)) &&
        all(tab$PValue >= 0 & tab$PValue <= 1) && all(is.finite(tab$FDR)),
      BH = isTRUE(all.equal(p.adjust(tab$PValue, "BH"), tab$FDR, tolerance = 1e-10)),
      gene_filter = !anyDuplicated(tab$gene) && setequal(tab$gene, z$filter[tested == TRUE]$gene),
      design = qr(z$design)$rank == ncol(z$design) &&
        identical(as.numeric(z$design[, "subtypeARMS"]), as.numeric(z$metadata$subtype == "ARMS"))
    )
    if (name != "sensitivity_clinical_ID_exact_only") {
      deg <- fread(file.path(out, paste0(name, "_DEGs.tsv")))
      flags["DEG_export"] <- setequal(deg$gene, tab[FDR < 0.05 & abs(logFC) >= 1]$gene)
    }
    checks <- c(checks, setNames(flags, paste(name, names(flags), sep = "/")))
  }
  checks["plots"] <- all(file.info(file.path(out, c("DE_volcano.pdf", "DE_volcano.png",
                                                   "QC_PCA.pdf", "QC_PCA.png")))$size > 0)
  passed <- !is.na(checks) & checks
  write_tsv(data.table(check = names(checks), status = ifelse(passed, "PASS", "FAIL")), out, "VALIDATION.tsv")
  if (!all(passed)) stop("Validation failed: ", paste(names(checks)[!passed], collapse = ", "))
}

compare_reference <- function(out, reference_dir) {
  compare <- function(name, key, columns) {
    actual <- fread(file.path(out, name))
    expected <- fread(file.path(reference_dir, name))
    stopifnot(!anyDuplicated(actual[[key]]), !anyDuplicated(expected[[key]]),
              setequal(actual[[key]], expected[[key]]))
    actual <- actual[match(expected[[key]], actual[[key]])]
    rbindlist(lapply(columns, function(col) {
      obs <- actual[[col]]
      ref <- expected[[col]]
      same <- (is.na(obs) & is.na(ref)) |
        (!is.na(obs) & !is.na(ref) & abs(obs - ref) <= 1e-6)
      data.table(analysis = expected[[key]], metric = col, reference = ref, observed = obs, match = same)
    }))
  }
  cols <- c("ERMS_samples", "ARMS_samples", "donors", "tested_genes", "ARMS_up", "ERMS_up", "patient_correlation")
  comparisons <- rbindlist(list(
    compare("DE_summary.tsv", "analysis", c(cols, "FDR05")),
    compare("clinical_ID_sensitivity_summary.tsv", "analysis", cols),
    compare("sensitivity_consistency_summary.tsv", "metric", "value")
  ))
  write_tsv(comparisons, out, "REFERENCE_COMPARISON.tsv")
  if (!all(comparisons$match)) warning("Reference differences recorded in REFERENCE_COMPARISON.tsv.")
}

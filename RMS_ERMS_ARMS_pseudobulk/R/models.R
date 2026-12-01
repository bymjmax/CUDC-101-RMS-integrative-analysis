write_tsv <- function(x, out, name) {
  fwrite(x, file.path(out, name), sep = "\t")
}

fit_subtype <- function(counts, m, blocked = TRUE) {
  # Always select columns by sample ID, including after subsetting the cohort.
  counts <- counts[, m$sample_id, drop = FALSE]
  design <- model.matrix(~ recent_chemo + subtype, data = m)
  stopifnot(qr(design)$rank == ncol(design), "subtypeARMS" %in% colnames(design))
  y <- DGEList(counts = counts)
  keep <- filterByExpr(y, design = design)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  rho <- NA_real_
  if (blocked) {
    initial <- voom(y, design, plot = FALSE)
    initial_rho <- duplicateCorrelation(initial, design, block = m$donor_id)$consensus.correlation
    stopifnot(is.finite(initial_rho))
    v <- voom(y, design, block = m$donor_id, correlation = initial_rho, plot = FALSE)
    rho <- duplicateCorrelation(v, design, block = m$donor_id)$consensus.correlation
    stopifnot(is.finite(rho))
    fit <- lmFit(v, design, block = m$donor_id, correlation = rho)
    fit <- eBayes(fit, robust = TRUE)
    tab <- as.data.table(topTable(fit, coef = "subtypeARMS", number = Inf, sort.by = "P"),
                         keep.rownames = "gene")
    setnames(tab, c("P.Value", "adj.P.Val"), c("PValue", "FDR"))
    expression <- v$E
    method <- "TMM voom limma; patient-blocked duplicateCorrelation; recent-chemo adjusted"
  } else {
    stopifnot(!anyDuplicated(m$donor_id))
    y <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y, design, robust = TRUE)
    test <- glmQLFTest(fit, coef = match("subtypeARMS", colnames(design)))
    tab <- as.data.table(topTags(test, n = Inf, sort.by = "PValue")$table, keep.rownames = "gene")
    expression <- cpm(y, log = TRUE, prior.count = 2)
    method <- "TMM edgeR robust QL; one metadata-selected specimen per patient; recent-chemo adjusted"
  }
  tab[, direction := fifelse(logFC > 0, "ARMS_higher", "ERMS_higher")]
  tab[, DE_FDR05_absLog2FC1 := FDR < 0.05 & abs(logFC) >= 1]
  samples <- copy(m)
  samples[, library_UMI_before_filter := colSums(counts)]
  samples[, library_UMI_tested := colSums(y$counts)]
  samples[, TMM_factor := y$samples$norm.factors]
  list(results = tab, expression = expression, metadata = m, design = design, correlation = rho,
       method = method, samples = samples, filter = data.table(gene = rownames(counts), tested = keep))
}

export_model <- function(model, name, out) {
  tab <- model$results
  file <- function(suffix) paste0(name, suffix)
  if (name == "sensitivity_clinical_ID_exact_only") {
    # The original clinical-ID result and metadata have a smaller export schema.
    cols <- setdiff(names(tab), c("direction", "DE_FDR05_absLog2FC1"))
    write_tsv(tab[, ..cols], out, file("_all_tested.tsv"))
    write_tsv(model$metadata, out, file("_samples.tsv"))
  } else {
    deg <- tab[DE_FDR05_absLog2FC1 == TRUE]
    write_tsv(tab, out, file("_all_tested.tsv"))
    write_tsv(deg, out, file("_DEGs.tsv"))
    fwrite(deg[logFC > 0], file.path(out, file("_ARMS_up.csv")))
    fwrite(deg[logFC < 0], file.path(out, file("_ERMS_up.csv")))
    write_tsv(model$filter, out, file("_gene_filter.tsv"))
    write_tsv(model$samples, out, file("_samples.tsv"))
    write_tsv(as.data.table(model$design, keep.rownames = "row"), out, file("_design.tsv"))
    write_tsv(as.data.table(model$expression, keep.rownames = "gene"), out, file("_normalized_logCPM.tsv.gz"))
  }
}

model_summary <- function(model, name) {
  m <- model$metadata
  tab <- model$results
  data.table(analysis = name, method = model$method, ERMS_samples = sum(m$subtype == "ERMS"),
             ARMS_samples = sum(m$subtype == "ARMS"), donors = uniqueN(m$donor_id),
             tested_genes = nrow(tab), FDR05 = sum(tab$FDR < 0.05),
             ARMS_up = sum(tab$DE_FDR05_absLog2FC1 & tab$logFC > 0),
             ERMS_up = sum(tab$DE_FDR05_absLog2FC1 & tab$logFC < 0),
             patient_correlation = model$correlation)
}

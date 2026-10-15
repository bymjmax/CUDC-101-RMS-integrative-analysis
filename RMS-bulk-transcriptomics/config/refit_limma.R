# Explicit alternative: fit limma to a matched real expression matrix.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
sys.source(file.path(root, "config", "config.R"), envir = environment())
config$run_label <- "limma_refit"
config$input$mode <- "limma"
config$input$rdata_file <- NULL
config$input$expression_file <- "data/input/expression_log2tpm.tsv"
config$input$expression_orientation <- "genes_by_samples"
config$input$expression_gene_column <- "gene_symbol"
config$input$upstream_method <- "limma: model.matrix(~subtype), lmFit, eBayes(trend=TRUE, robust=FALSE)"
# A newly fitted model is not forced to reproduce a historical DEG count.
config$de$expected_n <- NULL

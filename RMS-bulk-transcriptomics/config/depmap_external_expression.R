# Adapter for the files named in the latest uploaded real-sample TOP50 script.
# This file is an explicit configuration example; no sample counts are assumed.
# It is sourced from a minimal environment, so obtain the root from --file.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
sys.source(file.path(root, "config", "config.R"), envir = environment())

config$run_label <- "depmap_expression"
config$input$expression_file <- "data/input/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
config$input$expression_orientation <- "samples_by_genes"
config$input$expression_sample_column <- "ModelID"
config$input$sample_metadata_file <- "data/input/ARMS_VS_ERMS.xlsx"
# Use exact headers from your workbook. Column spelling is preserved.
config$input$metadata_sample_column <- "DepMap ID"
config$input$metadata_subtype_column <- "Subtype"
config$input$metadata_label_column <- "Cell line name"
config$input$expression_scale <- "log2_tpm_plus1"
# The uploaded heatmap used this expression filename, whereas earlier chats
# mention CCLE 19Q1. Until the releases/sample identities are matched, this
# adapter labels the visualization as external and cannot prove 432-gene origin.
config$input$heatmap_cohort_relation <- "external_visualization"
config$input$expression_dataset_release <- "User-supplied DepMap release; fill in the exact release"
# Keep strict selection. If protein-coding-only data omit requested pseudogenes,
# provide the matching all-gene matrix or explicitly choose 'available'.

source("config/config.R")
config$ottm$export_file <- NULL # Use existing OTTM-recommended drug list; target availability cannot be reconstructed from this list alone.
config$ottm$drug_txt_file <- "data/RMS_Drug.txt"
config$prism$summary_file <- "data/meanLFC_portal_12RMS_902nonRMS.csv"
config$prism$summary_columns <- list(
 compound_sample="compound sample",
 RMS_mean_log2FC="mean log2 fold change of 12 ARMS+ERMS models PRISM Repurposing Public 24Q2",
 NonRMS_mean_log2FC="mean log2 fold change of 902 Not RMS models PRISM Repurposing Public 24Q2"
)
# For an old 13-model query edit the exact header here and portal_rms_query_n; never just rename 13 to 12.

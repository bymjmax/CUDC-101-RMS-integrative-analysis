# Adapt the original data/DepMap layout without embedding a personal Windows path.
source("config/config.R")
data_root <- Sys.getenv("RMS_DATA_DIR", "data")
config$compound$file <- file.path(data_root, "DepMap", "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv")
config$ottm$export_file <- NULL
config$ottm$drug_txt_file <- file.path(data_root, "RMS_Drug.txt")
config$prism$summary_file <- file.path(data_root, "mean log2 fold change of 12 ARMS+ERMS models vs mean log2 fold change of 902 Not RMS models filtered by RMS_Drug.csv")
config$prism$summary_columns <- list(compound_sample="compound sample", RMS_mean_log2FC="mean log2 fold change of 12 ARMS+ERMS models PRISM Repurposing Public 24Q2", NonRMS_mean_log2FC="mean log2 fold change of 902 Not RMS models PRISM Repurposing Public 24Q2")
config$gdsc$dose_file <- file.path(data_root,"sanger-dose-response.csv")
config$gdsc$rms_reference_file <- file.path(data_root,"DepMap","ARMS VS ERMS-1.xlsx")
config$gdsc$rms_columns <- list(depmap_id="DepMap ID",cell_name="cell line name",subtype="subtype")
# Original targets require a separate OTTM export, not just the drug-name list.

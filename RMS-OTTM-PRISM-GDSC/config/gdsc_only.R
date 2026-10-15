source("config/config.R")
config$modules <- "gdsc"
# To redraw the original exported GDSC_RMS_parameter_table.csv:
# config$gdsc$mode <- "parameter_table"
# config$gdsc$parameter_file <- "data/GDSC_RMS_parameter_table.csv"
# Duplicate rows, if intentionally retained in the original plot, require explicit review:
# config$gdsc$duplicate_policy <- "keep_rows"

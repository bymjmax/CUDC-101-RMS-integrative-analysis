#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) && !identical(args, "--from-nuclei")) {
  stop("Usage: Rscript scripts/install_dependencies.R [--from-nuclei]")
}
cran <- c("data.table", "statmod", "ggplot2", "ggrepel", "ragg", "systemfonts")
if (identical(args, "--from-nuclei")) cran <- c(cran, "Matrix", "SeuratObject", "R.utils")
available <- function(pkg) requireNamespace(pkg, quietly = TRUE)
missing <- cran[!vapply(cran, available, logical(1))]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
bioc <- c("limma", "edgeR")
missing <- bioc[!vapply(bioc, available, logical(1))]
if (length(missing)) {
  if (!available("BiocManager")) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install(missing, ask = FALSE, update = FALSE)
}
failed <- c(cran, bioc)[!vapply(c(cran, bioc), available, logical(1))]
if (length(failed)) stop("Packages still unavailable: ", paste(failed, collapse = ", "))
if (identical(args, "--from-nuclei") && packageVersion("SeuratObject") < "5.0.0") {
  stop("SeuratObject >= 5.0.0 is required for RNA counts layers.")
}
message("Dependencies are available.")

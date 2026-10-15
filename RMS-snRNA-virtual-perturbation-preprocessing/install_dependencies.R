#!/usr/bin/env Rscript

cran_packages <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table", "ggplot2", "patchwork",
  "BiocManager"
)
missing_cran <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_cran)) install.packages(missing_cran)

bioc_packages <- c("SingleR", "celldex", "SummarizedExperiment", "infercnv")
missing_bioc <- bioc_packages[
  !vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

cat("Dependency installation completed. Run scripts/00_preflight.R next.\n")


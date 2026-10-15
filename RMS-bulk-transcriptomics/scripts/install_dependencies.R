#!/usr/bin/env Rscript
# Deliberate setup step; the analysis script never silently installs packages.
args <- commandArgs(trailingOnly = TRUE)
compatible <- "--compatible" %in% args
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
cran <- c("data.table", "ggplot2", "ggrepel", "pheatmap", "readxl", "renv")
bioc <- c("limma", "clusterProfiler", "org.Hs.eg.db", "GO.db", "AnnotationDbi",
          "KEGGREST", "fgsea", "BiocParallel", "Biobase")
minor <- strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1]
if (!compatible && !(R.version$major == "4" && minor == "5")) {
  stop("For the historical R 4.5.x / Bioconductor 3.21 setup, use R 4.5.x. For a compatibility run on your R version, pass --compatible and record sessionInfo.", call. = FALSE)
}
version <- if (compatible) as.character(BiocManager::version()) else "3.21"
missing_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) install.packages(missing_cran)
missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, version = version, ask = FALSE, update = FALSE)
missing <- c(cran, bioc)[!vapply(c(cran, bioc), requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Installation incomplete: ", paste(missing, collapse = ", "), call. = FALSE)
cat("Dependencies available. Bioconductor target:", version, "\n")
print(utils::sessionInfo())

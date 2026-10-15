#!/usr/bin/env Rscript
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("data.table", "igraph", "ggplot2", "ggrepel", "httr", "renv", "BiocManager")
needed <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(needed)) install.packages(needed)
bioc <- c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "GO.db", "KEGGREST")
needed <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(needed)) BiocManager::install(needed, ask = FALSE, update = FALSE)
message("Dependencies installed. Freeze the actual successful analysis environment with scripts/freeze_environment.R.")

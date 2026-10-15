#!/usr/bin/env Rscript
# Run from the repository root after validating the real-data analysis.
# Creates a lockfile from the installed, observed versions; no historic versions
# or successful scientific results are invented.
if (!requireNamespace("renv", quietly = TRUE)) stop("Install renv first.", call. = FALSE)
packages <- c("data.table", "ggplot2", "ggrepel", "pheatmap", "readxl",
              "limma", "clusterProfiler", "org.Hs.eg.db", "GO.db", "AnnotationDbi",
              "KEGGREST", "fgsea", "BiocParallel", "Biobase")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "), call. = FALSE)
renv::snapshot(project = getwd(), packages = packages, lockfile = "renv.lock", prompt = FALSE)
cat("Observed software versions saved to renv.lock. Keep the reference-snapshot checksums with the scientific release.\n")

#!/usr/bin/env Rscript
if(!requireNamespace("renv",quietly=TRUE))stop("Install renv first; run only after validating real study inputs")
renv::snapshot(prompt=FALSE)

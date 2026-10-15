#!/usr/bin/env Rscript
path <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))][1L])
root <- dirname(dirname(normalizePath(path, mustWork = TRUE)))
if (!requireNamespace("renv", quietly = TRUE)) stop("Install renv first.", call. = FALSE)
# Record real installed dependencies; do not manufacture a lockfile for an
# untested historical environment. DESCRIPTION lists analysis dependencies.
renv::snapshot(project = root, type = "explicit", prompt = FALSE)
message("Commit renv.lock after a successful real-data run. R itself must also match its recorded version.")

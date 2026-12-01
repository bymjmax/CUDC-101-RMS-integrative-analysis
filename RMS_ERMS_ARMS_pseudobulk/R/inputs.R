read_sample_metadata <- function(path) {
  m <- fread(path)
  required <- c("sample_id", "donor_id", "subtype", "recent_chemo", "mapping_note",
                "independent_representative")
  if (!all(required %in% names(m)) || anyNA(m[, ..required])) {
    stop("Sample metadata must contain complete values for: ", paste(required, collapse = ", "))
  }
  stopifnot(!anyDuplicated(m$sample_id), all(nzchar(m$sample_id)), all(nzchar(m$donor_id)),
            all(m$subtype %in% c("ERMS", "ARMS")),
            all(m$recent_chemo %in% c("NotRecent", "Recent")),
            all(m$independent_representative %in% c(0, 1)))
  m[, subtype := factor(subtype, levels = c("ERMS", "ARMS"))]
  m[, recent_chemo := factor(recent_chemo, levels = c("NotRecent", "Recent"))]
  by_donor <- m[, .(subtypes = uniqueN(subtype), representatives = sum(independent_representative)),
                by = donor_id]
  stopifnot(all(by_donor$subtypes == 1L), all(by_donor$representatives == 1L))
  m
}

align_counts <- function(pb, m) {
  for (group in c("malignant", "all_cells")) {
    z <- pb[[group]]$counts
    n <- as.data.table(pb[[group]]$cells)
    ids <- m$sample_id
    stopifnot(is.matrix(z), is.numeric(z), nrow(z) > 0, !is.null(rownames(z)),
              !anyNA(rownames(z)), all(nzchar(rownames(z))), !anyDuplicated(rownames(z)),
              !anyDuplicated(colnames(z)), setequal(colnames(z), ids),
              all(is.finite(z)), all(z >= 0), all(z == round(z)), all(colSums(z) > 0),
              all(c("sample_id", "n_cells") %in% names(n)), !anyDuplicated(n$sample_id),
              setequal(n$sample_id, ids), all(is.finite(n$n_cells)), all(n$n_cells > 0),
              all(n$n_cells == round(n$n_cells)))
    pb[[group]]$counts <- z[, ids, drop = FALSE]
    pb[[group]]$cells <- n[match(ids, n$sample_id)]
  }
  stopifnot(identical(rownames(pb$malignant$counts), rownames(pb$all_cells$counts)),
            all(pb$malignant$counts <= pb$all_cells$counts),
            all(pb$malignant$cells$n_cells <= pb$all_cells$cells$n_cells),
            all(pb$malignant$cells$n_cells >= 50))
  pb
}

aggregate_nuclei <- function(object_path, class_path, m, out) {
  x <- readRDS(object_path)
  assay <- x[["RNA"]]
  layers <- SeuratObject::Layers(assay, search = NA)
  split_layers <- grep("^counts[.]", layers, value = TRUE)
  if (length(split_layers)) {
    if ("counts" %in% layers) stop("Resolve the overlapping joined and split RNA counts layers.")
    assay <- SeuratObject::JoinLayers(assay, layers = "^counts[.]", new = "counts")
  }
  if (!"counts" %in% SeuratObject::Layers(assay, search = NA)) stop("RNA counts layer missing.")
  counts <- SeuratObject::LayerData(assay, layer = "counts")
  md <- as.data.table(x[[]], keep.rownames = "cell")
  cls <- fread(class_path, select = c("cell", "Step04R2_final_class"))
  stopifnot("sample_id" %in% names(md), !anyDuplicated(md$cell), !anyDuplicated(cls$cell),
            !anyDuplicated(colnames(counts)), setequal(md$cell, colnames(counts)),
            setequal(md$sample_id, m$sample_id))
  md <- md[match(colnames(counts), md$cell)]
  md[, class := cls$Step04R2_final_class[match(cell, cls$cell)]]
  values <- if (inherits(counts, "sparseMatrix")) methods::as(counts, "dgCMatrix")@x else as.vector(counts)
  stopifnot(!anyNA(md$class), all(nzchar(md$class)), all(is.finite(values)),
            all(values >= 0), all(values == round(values)))
  aggregate_group <- function(keep) {
    selected <- counts[, keep, drop = FALSE]
    groups <- match(md$sample_id[keep], m$sample_id)
    membership <- Matrix::sparseMatrix(i = seq_along(groups), j = groups, x = 1,
                                       dims = c(length(groups), nrow(m)))
    z <- as.matrix(selected %*% membership)
    colnames(z) <- m$sample_id
    stopifnot(sum(z) == sum(selected))
    list(counts = z, cells = data.table(sample_id = m$sample_id,
                                        n_cells = tabulate(groups, nbins = nrow(m))))
  }
  pb <- list(malignant = aggregate_group(md$class == "malignant_candidate"),
             all_cells = aggregate_group(rep(TRUE, nrow(md))))
  pb <- align_counts(pb, m)
  saveRDS(pb, file.path(out, "pseudobulk_counts.rds"))
  for (group in names(pb)) {
    write_tsv(as.data.table(pb[[group]]$counts, keep.rownames = "gene"), out,
              paste0("counts_", group, ".tsv.gz"))
    write_tsv(pb[[group]]$cells, out, paste0("cell_numbers_", group, ".tsv"))
  }
  write_tsv(md[, .(n_cells = .N), by = .(sample_id, class)], out, "cell_class_composition.tsv")
  writeLines(c(basename(object_path), basename(class_path), capture.output(sessionInfo())),
             file.path(out, "aggregation_provenance.txt"))
  pb
}

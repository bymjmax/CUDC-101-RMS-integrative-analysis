`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

require_packages <- function(packages) {
  missing <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop(
      "Missing required R packages: ", paste(missing, collapse = ", "),
      ". Install them before running this step."
    )
  }
  invisible(TRUE)
}

ensure_output_dirs <- function(cfg) {
  dirs <- unique(unlist(cfg$paths, use.names = FALSE))
  invisible(vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

assert_file <- function(path, label = basename(path)) {
  if (!nzchar(path) || !file.exists(path)) {
    stop(label, " was not found: ", path)
  }
  invisible(normalizePath(path, winslash = "/", mustWork = TRUE))
}

assert_columns <- function(x, columns, label = deparse(substitute(x))) {
  missing <- setdiff(columns, colnames(x))
  if (length(missing)) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

atomic_save_rds <- function(object, path, compress = TRUE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  saveRDS(object, tmp, compress = compress)
  if (!file.rename(tmp, path)) stop("Failed to move temporary RDS into place: ", path)
  invisible(path)
}

write_session_info <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  sink(path)
  on.exit(sink(), add = TRUE)
  cat("Timestamp: ", format(Sys.time(), tz = "UTC"), " UTC\n\n", sep = "")
  print(sessionInfo())
  invisible(path)
}

get_assay_layer <- function(object, assay = "RNA", layer = "counts") {
  if (!assay %in% SeuratObject::Assays(object)) {
    stop("Assay '", assay, "' is absent from the Seurat object.")
  }

  out <- tryCatch(
    SeuratObject::LayerData(object, assay = assay, layer = layer),
    error = function(e) NULL
  )
  if (!is.null(out)) return(out)

  out <- tryCatch(
    Seurat::GetAssayData(object, assay = assay, slot = layer),
    error = function(e) NULL
  )
  if (!is.null(out)) return(out)

  stop(
    "Unable to read layer '", layer, "' from assay '", assay,
    "'. If this is a Seurat v5 object with split layers, run JoinLayers first."
  )
}

join_assay_layers_if_needed <- function(object, assay = "RNA", layer_pattern = "^counts") {
  layer_names <- tryCatch(
    SeuratObject::Layers(object, assay = assay, search = layer_pattern),
    error = function(e) character()
  )
  if (length(layer_names) > 1L) {
    object <- SeuratObject::JoinLayers(object, assay = assay)
  }
  object
}

save_plot_pair <- function(plot, stem, width, height, dpi = 500) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(paste0(stem, ".pdf"), plot, width = width, height = height)
  ggplot2::ggsave(
    paste0(stem, ".png"), plot, width = width, height = height, dpi = dpi
  )
  invisible(stem)
}

choose_reduction <- function(object, preferred = c("umap_malignant", "umap_integrated", "umap")) {
  available <- names(object@reductions)
  hit <- preferred[preferred %in% available]
  if (!length(hit)) return(NA_character_)
  hit[[1L]]
}

normalize_developmental_state <- function(x) {
  key <- trimws(as.character(x))
  key <- gsub("[- ]+", "_", key)
  key <- gsub("__+", "_", key)
  aliases <- c(
    mesoderm_like = "Mesoderm_like",
    progenitor_myoblast = "Progenitor_myoblast",
    myocyte_myotube = "Myocyte_myotube",
    late_myocyte = "Late_myocyte"
  )
  normalized <- unname(aliases[tolower(key)])
  normalized[is.na(key) | !nzchar(key)] <- NA_character_
  normalized
}

select_existing_file <- function(paths, label) {
  hits <- paths[file.exists(paths)]
  if (!length(hits)) {
    stop(label, " was not found. Checked:\n", paste(" -", paths, collapse = "\n"))
  }
  hits[[1L]]
}

record_object_summary <- function(object, path, extra = list()) {
  md <- object@meta.data
  summary <- data.table::data.table(
    metric = c("n_features", "n_cells", names(extra)),
    value = as.character(c(nrow(object), ncol(object), unlist(extra, use.names = FALSE)))
  )
  data.table::fwrite(summary, path, sep = "\t")
  invisible(summary)
}


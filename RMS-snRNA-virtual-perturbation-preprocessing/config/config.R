# Central configuration. Every value can be overridden through an environment
# variable so that no personal server path is committed to GitHub.

env_chr <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

env_int <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(as.integer(default))
  parsed <- suppressWarnings(as.integer(value))
  if (is.na(parsed)) stop(name, " must be an integer; received: ", value)
  parsed
}

env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(as.numeric(default))
  parsed <- suppressWarnings(as.numeric(value))
  if (is.na(parsed)) stop(name, " must be numeric; received: ", value)
  parsed
}

env_flag <- function(name, default = FALSE) {
  value <- tolower(Sys.getenv(name, unset = if (default) "true" else "false"))
  if (!value %in% c("true", "false", "1", "0", "yes", "no")) {
    stop(name, " must be true/false, 1/0, or yes/no; received: ", value)
  }
  value %in% c("true", "1", "yes")
}

repo_root <- env_chr("RMS_REPO_ROOT", getwd())
repo_root <- normalizePath(repo_root, winslash = "/", mustWork = TRUE)

results_dir <- env_chr("RMS_RESULTS_DIR", file.path(repo_root, "results"))
raw_dir <- env_chr(
  "RMS_RAW_DIR",
  file.path(repo_root, "data", "raw", "GSE174376", "patient_sc")
)

CFG <- list(
  repo_root = repo_root,
  raw_dir = raw_dir,
  results_dir = results_dir,
  seed = env_int("RMS_RANDOM_SEED", 1234L),
  save_intermediates = env_flag("RMS_SAVE_INTERMEDIATES", TRUE),
  paths = list(
    qc = file.path(results_dir, "01_QC"),
    objects = file.path(results_dir, "02_objects"),
    figures = file.path(results_dir, "03_figures"),
    tables = file.path(results_dir, "04_tables"),
    logs = file.path(results_dir, "05_logs"),
    infercnv = file.path(results_dir, "06_inferCNV"),
    perturbation = file.path(results_dir, "07_virtual_perturbation"),
    perturbation_inputs = file.path(
      results_dir, "07_virtual_perturbation", "inputs"
    )
  ),
  metadata = list(
    samples = file.path(repo_root, "metadata", "gse174376_samples.tsv"),
    infercnv_references = file.path(
      repo_root, "metadata", "infercnv_reference_clusters.tsv"
    ),
    malignancy_decisions = file.path(
      repo_root, "metadata", "malignancy_cluster_decisions.tsv"
    )
  ),
  qc = list(
    min_cells_per_gene = 3L,
    min_features = env_int("RMS_MIN_FEATURES", 400L),
    max_features = env_int("RMS_MAX_FEATURES", 7000L),
    max_percent_mt = env_num("RMS_MAX_PERCENT_MT", 10)
  ),
  integration = list(
    nfeatures = env_int("RMS_INTEGRATION_NFEATURES", 2000L),
    npcs = env_int("RMS_INTEGRATION_NPCS", 50L),
    dims = seq_len(env_int("RMS_INTEGRATION_DIMS", 30L)),
    resolution = env_num("RMS_CLUSTER_RESOLUTION", 0.4)
  ),
  infercnv = list(
    gene_order_file = env_chr(
      "RMS_GENE_ORDER_FILE",
      file.path(repo_root, "data", "reference", "hg19_gene_order.txt")
    ),
    gene_order_url = env_chr(
      "RMS_GENE_ORDER_URL",
      "https://data.broadinstitute.org/Trinity/CTAT/cnv/gencode_v19_gene_pos.txt"
    ),
    allow_reference_download = env_flag("RMS_ALLOW_REFERENCE_DOWNLOAD", TRUE),
    cutoff = env_num("RMS_INFERCNV_CUTOFF", 0.1),
    threads = env_int("RMS_INFERCNV_THREADS", 16L),
    score_center = env_chr("RMS_INFERCNV_SCORE_CENTER", "auto"),
    score_chunk_size = env_int("RMS_INFERCNV_SCORE_CHUNK", 1000L)
  ),
  development = list(
    state_column = "developmental_state_final",
    allowed_states = c(
      "Mesoderm_like",
      "Progenitor_myoblast",
      "Myocyte_myotube",
      "Late_myocyte"
    ),
    verified_rds = env_chr("RMS_DEVELOPMENTAL_RDS", ""),
    annotation_file = env_chr(
      "RMS_DEVELOPMENTAL_ANNOTATIONS",
      file.path(repo_root, "metadata", "developmental_state_by_cell.tsv.gz")
    )
  ),
  balance = list(
    sample_column = env_chr("RMS_BALANCE_SAMPLE_COLUMN", "sample_id"),
    nuclei_per_sample = env_int("RMS_NUCLEI_PER_SAMPLE", 600L),
    expected_samples = env_int("RMS_EXPECTED_SN_SAMPLES", 18L)
  ),
  grn = list(
    target_genes = c("EGFR", "ERBB2"),
    n_hvg = env_int("RMS_GRN_N_HVG", 1500L),
    min_detected_cells = env_int("RMS_GRN_MIN_DETECTED_CELLS", 20L),
    scale_factor = env_num("RMS_GRN_SCALE_FACTOR", 10000),
    save_dense_matrix = env_flag("RMS_GRN_SAVE_DENSE", TRUE)
  )
)


#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

required <- c(
  "Matrix", "MASS", "data.table", "scTenifoldNet", "scTenifoldKnk"
)
missing <- required[
  !vapply(required, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing) > 0) {
  stop("Missing R packages: ", paste(missing, collapse = ", "))
}

suppressPackageStartupMessages({
  library(Matrix)
  library(MASS)
  library(data.table)
  library(scTenifoldNet)
  library(scTenifoldKnk)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript 03_run_context_KO_OE.R <normal_muscle_control|malignant_matched>")
}
CONTEXT <- args[1]
valid_contexts <- c("normal_muscle_control", "malignant_matched")
if (!CONTEXT %in% valid_contexts) {
  stop("Invalid context: ", CONTEXT)
}

get_env_num <- function(name, default) {
  as.numeric(Sys.getenv(name, unset = as.character(default)))
}
get_env_int <- function(name, default) {
  as.integer(get_env_num(name, default))
}
get_env_logical <- function(name, default) {
  value <- toupper(Sys.getenv(name, unset = as.character(default)))
  value %in% c("TRUE", "T", "1", "YES", "Y")
}

PROJECT_ROOT <- Sys.getenv(
  "PROJECT_ROOT",
  unset = "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260714 scTenifoldKnk_control"
)
RESULT_DIR <- Sys.getenv("RESULT_DIR", unset = file.path(PROJECT_ROOT, "result"))

INPUT_DIR <- file.path(RESULT_DIR, "02_common_inputs", "matrices")
OUT_DIR <- file.path(RESULT_DIR, "03_context_perturbations", CONTEXT)
NET_DIR <- file.path(OUT_DIR, "networks")
REP_DIR <- file.path(OUT_DIR, "replicates")
TAB_DIR <- file.path(OUT_DIR, "tables")

for (d in c(OUT_DIR, NET_DIR, REP_DIR, TAB_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

counts_file <- file.path(INPUT_DIR, paste0(CONTEXT, "_counts_common.rds"))
norm_file <- file.path(INPUT_DIR, paste0(CONTEXT, "_log_normalized_common.rds"))

stopifnot(file.exists(counts_file), file.exists(norm_file))

counts <- readRDS(counts_file)
norm_matrix <- readRDS(norm_file)

TARGETS <- c("EGFR", "ERBB2")
stopifnot(all(TARGETS %in% rownames(norm_matrix)))
stopifnot(identical(rownames(counts), rownames(norm_matrix)))
stopifnot(identical(colnames(counts), colnames(norm_matrix)))

RANDOM_SEED <- get_env_int("RANDOM_SEED", 1234)
N_REPLICATES <- get_env_int("N_REPLICATES", 3)
N_CORES <- get_env_int("N_CORES", 8)

NC_NNET <- get_env_int("NC_NNET", 10)
NC_NCELLS <- get_env_int("NC_NCELLS", 500)
NC_NCOMP <- get_env_int("NC_NCOMP", 3)
NC_Q <- get_env_num("NC_Q", 0.9)
NC_SCALE_SCORES <- get_env_logical("NC_SCALE_SCORES", TRUE)
NC_SYMMETRIC <- get_env_logical("NC_SYMMETRIC", FALSE)
NC_LAMBDA <- get_env_num("NC_LAMBDA", 0)

TD_K <- get_env_int("TD_K", 3)
TD_MAX_ITER <- get_env_int("TD_MAX_ITER", 1000)
TD_MAX_ERROR <- get_env_num("TD_MAX_ERROR", 1e-5)
TD_N_DECIMAL <- get_env_int("TD_N_DECIMAL", 3)
MA_NDIM <- get_env_int("MA_NDIM", 2)
OE_ADD_COUNT <- get_env_num("OE_ADD_COUNT", 1)

context_seed_offset <- ifelse(CONTEXT == "normal_muscle_control", 200000L, 100000L)

strict_direction_common <- function(X, lambda = 1) {
  S <- as.matrix(X)
  S[abs(S) < abs(t(S))] <- 0
  O <- (((1 - lambda) * X) + (lambda * S))
  Matrix::Matrix(O)
}

make_consensus_network <- function(X, seed_value) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"

  if (anyNA(X) || any(!is.finite(X))) {
    stop("Network input matrix contains invalid values.")
  }

  set.seed(seed_value)
  effective_cells <- min(NC_NCELLS, ncol(X))

  ensemble <- scTenifoldNet::makeNetworks(
    X = X,
    q = NC_Q,
    nNet = NC_NNET,
    nCells = effective_cells,
    scaleScores = NC_SCALE_SCORES,
    symmetric = NC_SYMMETRIC,
    nComp = NC_NCOMP,
    nCores = N_CORES
  )

  decomposition <- scTenifoldNet::tensorDecomposition(
    xList = ensemble,
    K = TD_K,
    maxError = TD_MAX_ERROR,
    maxIter = TD_MAX_ITER,
    nDecimal = TD_N_DECIMAL
  )

  W <- decomposition$X
  W <- strict_direction_common(W, lambda = NC_LAMBDA)
  W <- as.matrix(W)
  diag(W) <- 0
  W <- t(W)

  if (is.null(rownames(W)) || is.null(colnames(W))) {
    rownames(W) <- rownames(X)
    colnames(W) <- rownames(X)
  }

  W <- W[rownames(X), rownames(X), drop = FALSE]
  W
}

d_regulation_common <- function(manifold_output, excluded_targets) {
  gene_list <- rownames(manifold_output)
  gene_list <- gene_list[grepl("^X_", gene_list)]
  gene_list <- sub("^X_", "", gene_list)

  expected_gene_list <- rownames(manifold_output)
  expected_gene_list <- expected_gene_list[grepl("^Y_", expected_gene_list)]
  expected_gene_list <- sub("^Y_", "", expected_gene_list)

  if (!identical(gene_list, expected_gene_list)) {
    stop("X_ and Y_ genes are not identically ordered after manifold alignment.")
  }

  n_genes <- length(gene_list)

  distance_metric <- vapply(
    seq_len(n_genes),
    function(i) {
      x_coord <- manifold_output[i, ]
      y_coord <- manifold_output[i + n_genes, ]
      as.numeric(stats::dist(rbind(x_coord, y_coord)))
    },
    numeric(1)
  )

  positive_distance <- distance_metric[distance_metric > 0 & is.finite(distance_metric)]

  if (length(positive_distance) >= 20) {
    lambda_values <- seq(-2, 2, length.out = 1000)
    lambda_values <- lambda_values[lambda_values != 0]

    boxcox_result <- try(
      MASS::boxcox(
        positive_distance ~ 1,
        plot = FALSE,
        lambda = lambda_values
      ),
      silent = TRUE
    )
  } else {
    boxcox_result <- structure("insufficient", class = "try-error")
  }

  if (inherits(boxcox_result, "try-error")) {
    normalized_distance <- distance_metric
  } else {
    best_lambda <- boxcox_result$x[which.max(boxcox_result$y)]
    if (best_lambda < 0) {
      normalized_distance <- 1 / (pmax(distance_metric, 1e-12)^best_lambda)
    } else {
      normalized_distance <- distance_metric^best_lambda
    }
  }

  z_score <- as.numeric(scale(normalized_distance))

  output <- data.table(
    gene = gene_list,
    distance = distance_metric,
    Z = z_score
  )

  background <- !output$gene %in% excluded_targets
  expected_distance_sq <- mean(output$distance[background]^2, na.rm = TRUE)

  if (!is.finite(expected_distance_sq) || expected_distance_sq <= 0) {
    stop("Invalid background expectation for differential regulation.")
  }

  output[, FC := (distance^2) / expected_distance_sq]
  output[, p.value := stats::pchisq(FC, df = 1, lower.tail = FALSE)]
  output[, p.adj := stats::p.adjust(p.value, method = "fdr")]
  output[, neg_log10_FDR := -log10(pmax(p.adj, 1e-300))]
  output[, significant_FDR := p.adj < 0.05]
  output[, significant_strict := p.adj < 0.05 & Z > 1]
  setorder(output, p.adj, -Z)
  output
}

run_alignment <- function(WT, perturbed, targets) {
  stopifnot(identical(rownames(WT), rownames(perturbed)))

  ma <- scTenifoldNet::manifoldAlignment(
    WT,
    perturbed,
    d = MA_NDIM,
    nCores = N_CORES
  )

  d_regulation_common(ma, excluded_targets = targets)
}

log_normalize_sparse <- function(count_matrix, scale_factor = 10000) {
  original_dimnames <- dimnames(count_matrix)

  lib <- Matrix::colSums(count_matrix)
  lib[lib <= 0] <- 1

  out <- count_matrix %*% Matrix::Diagonal(x = scale_factor / lib)
  out@x <- log1p(out@x)
  dimnames(out) <- original_dimnames

  if (!identical(dimnames(out), original_dimnames)) {
    stop("Normalized sparse matrix dimnames were not preserved.")
  }

  out
}

perturbation_plan_KO <- list(
  EGFR_single_KO = "EGFR",
  ERBB2_single_KO = "ERBB2",
  EGFR_ERBB2_double_KO = c("EGFR", "ERBB2")
)

perturbation_plan_OE <- list(
  EGFR_single_OE = "EGFR",
  ERBB2_single_OE = "ERBB2",
  EGFR_ERBB2_double_OE = c("EGFR", "ERBB2")
)

all_tables <- list()
runtime_list <- list()

for (replicate_id in seq_len(N_REPLICATES)) {
  rep_seed <- RANDOM_SEED + context_seed_offset + replicate_id * 1000L
  rep_out <- file.path(REP_DIR, paste0("replicate_", replicate_id))
  dir.create(rep_out, recursive = TRUE, showWarnings = FALSE)

  cat("\n============================================================\n")
  cat("Context:", CONTEXT, "| replicate:", replicate_id, "| seed:", rep_seed, "\n")
  cat("============================================================\n")

  wt_runtime <- system.time({
    WT <- make_consensus_network(norm_matrix, seed_value = rep_seed)
  })

  saveRDS(
    Matrix::Matrix(WT),
    file.path(NET_DIR, paste0("WT_network_replicate_", replicate_id, ".rds"))
  )

  # KO perturbations share one WT network within the context and replicate.
  for (run_name in names(perturbation_plan_KO)) {
    targets <- perturbation_plan_KO[[run_name]]
    KO <- WT
    KO[targets, ] <- 0

    run_runtime <- system.time({
      result_dt <- run_alignment(WT, KO, targets)
    })

    result_dt[, `:=`(
      context = CONTEXT,
      replicate = replicate_id,
      seed = rep_seed,
      perturbation = run_name,
      perturbation_type = "KO",
      targets = paste(targets, collapse = "+"),
      method = "shared_WT_zero_target_outgoing_edges"
    )]

    fwrite(
      result_dt,
      file.path(rep_out, paste0(run_name, "_differential_regulation.tsv")),
      sep = "\t"
    )

    all_tables[[paste(CONTEXT, replicate_id, run_name, sep = "__")]] <- result_dt

    runtime_list[[paste(CONTEXT, replicate_id, run_name, sep = "__")]] <- data.table(
      context = CONTEXT,
      replicate = replicate_id,
      seed = rep_seed,
      perturbation = run_name,
      network_build_seconds = unname(wt_runtime[["elapsed"]]),
      perturbation_seconds = unname(run_runtime[["elapsed"]])
    )
  }

  # OE perturbations use an additive count model and rebuild the perturbed GRN.
  for (run_name in names(perturbation_plan_OE)) {
    targets <- perturbation_plan_OE[[run_name]]

    counts_oe <- counts
    for (target in targets) {
      counts_oe[target, ] <- counts_oe[target, ] + OE_ADD_COUNT
    }

    norm_oe <- log_normalize_sparse(counts_oe)

    # Use the same replicate seed as the WT network so WT and OE network
    # construction use paired stochastic cell subsampling. This reduces
    # confounding from different random subsamples.
    oe_seed <- rep_seed
    oe_network_runtime <- system.time({
      OE <- make_consensus_network(norm_oe, seed_value = oe_seed)
    })

    run_runtime <- system.time({
      result_dt <- run_alignment(WT, OE, targets)
    })

    result_dt[, `:=`(
      context = CONTEXT,
      replicate = replicate_id,
      seed = oe_seed,
      perturbation = run_name,
      perturbation_type = "OE",
      targets = paste(targets, collapse = "+"),
      method = paste0(
        "add_", OE_ADD_COUNT,
        "_count_then_rebuild_GRN_paired_seed"
      )
    )]

    fwrite(
      result_dt,
      file.path(rep_out, paste0(run_name, "_differential_regulation.tsv")),
      sep = "\t"
    )

    saveRDS(
      Matrix::Matrix(OE),
      file.path(NET_DIR, paste0(run_name, "_network_replicate_", replicate_id, ".rds"))
    )

    all_tables[[paste(CONTEXT, replicate_id, run_name, sep = "__")]] <- result_dt

    runtime_list[[paste(CONTEXT, replicate_id, run_name, sep = "__")]] <- data.table(
      context = CONTEXT,
      replicate = replicate_id,
      seed = oe_seed,
      perturbation = run_name,
      network_build_seconds = unname(oe_network_runtime[["elapsed"]]),
      perturbation_seconds = unname(run_runtime[["elapsed"]])
    )
  }

  rm(WT)
  gc()
}

all_long <- rbindlist(all_tables, fill = TRUE)
runtime_dt <- rbindlist(runtime_list, fill = TRUE)

fwrite(all_long, file.path(TAB_DIR, "all_replicate_gene_wise_results.tsv.gz"), sep = "\t")
fwrite(runtime_dt, file.path(TAB_DIR, "runtime_summary.tsv"), sep = "\t")

primary <- all_long[replicate == 1]
fwrite(primary, file.path(TAB_DIR, "primary_replicate_gene_wise_results.tsv.gz"), sep = "\t")

stability <- all_long[, .(
  n_replicates = uniqueN(replicate),
  median_Z = median(Z, na.rm = TRUE),
  IQR_Z = IQR(Z, na.rm = TRUE),
  median_distance = median(distance, na.rm = TRUE),
  median_FDR = median(p.adj, na.rm = TRUE),
  strict_support_n = sum(significant_strict, na.rm = TRUE),
  strict_support_fraction = mean(significant_strict, na.rm = TRUE),
  FDR_support_fraction = mean(significant_FDR, na.rm = TRUE)
), by = .(
  context,
  perturbation,
  perturbation_type,
  targets,
  gene
)]

setorder(stability, perturbation, -strict_support_fraction, -median_Z)
fwrite(stability, file.path(TAB_DIR, "replicate_stability_summary.tsv.gz"), sep = "\t")

summary_dt <- all_long[, .(
  n_tested_genes = .N,
  n_FDR_lt_0_05 = sum(significant_FDR, na.rm = TRUE),
  n_FDR_lt_0_05_Z_gt_1 = sum(significant_strict, na.rm = TRUE)
), by = .(context, replicate, perturbation, perturbation_type, targets)]

fwrite(summary_dt, file.path(TAB_DIR, "perturbation_summary_by_replicate.tsv"), sep = "\t")

parameter_dt <- data.table(
  parameter = c(
    "CONTEXT", "RANDOM_SEED", "N_REPLICATES", "N_CORES",
    "NC_NNET", "NC_NCELLS", "NC_NCOMP", "NC_Q",
    "NC_SCALE_SCORES", "NC_SYMMETRIC", "NC_LAMBDA",
    "TD_K", "TD_MAX_ITER", "TD_MAX_ERROR", "TD_N_DECIMAL",
    "MA_NDIM", "OE_ADD_COUNT", "n_genes", "n_cells"
  ),
  value = as.character(c(
    CONTEXT, RANDOM_SEED, N_REPLICATES, N_CORES,
    NC_NNET, NC_NCELLS, NC_NCOMP, NC_Q,
    NC_SCALE_SCORES, NC_SYMMETRIC, NC_LAMBDA,
    TD_K, TD_MAX_ITER, TD_MAX_ERROR, TD_N_DECIMAL,
    MA_NDIM, OE_ADD_COUNT, nrow(norm_matrix), ncol(norm_matrix)
  ))
)
fwrite(parameter_dt, file.path(TAB_DIR, "analysis_parameters.tsv"), sep = "\t")

capture.output(sessionInfo(), file = file.path(OUT_DIR, "sessionInfo.txt"))

cat("\nCompleted context:", CONTEXT, "\n")
cat("Replicates:", N_REPLICATES, "\n")
cat("Output:", OUT_DIR, "\n")

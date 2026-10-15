#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(data.table)
})

PROJECT_ROOT <- Sys.getenv(
  "PROJECT_ROOT",
  unset = "/mnt/sda/Public/Project/0_TeamMember/yuhui/20260714 scTenifoldKnk_control"
)

DATA_DIR <- Sys.getenv("DATA_DIR", unset = file.path(PROJECT_ROOT, "data"))
RESULT_DIR <- Sys.getenv("RESULT_DIR", unset = file.path(PROJECT_ROOT, "result"))

INPUT_DIR <- file.path(DATA_DIR, "input")
OUT_DIR <- file.path(RESULT_DIR, "00_control_candidate_audit")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CLASS_FILE <- file.path(
  INPUT_DIR,
  "Step04R2_cell_level_consensus_classification.tsv.gz"
)

REVIEW_FILE <- file.path(
  INPUT_DIR,
  "patient_snRNA_Step04C2_original_cluster_normal_muscle_CNV_review.tsv"
)

DECISION_FILE <- file.path(
  INPUT_DIR,
  "patient_snRNA_Step04D_cluster_malignancy_decision.tsv"
)

stopifnot(file.exists(CLASS_FILE))
stopifnot(file.exists(REVIEW_FILE))
stopifnot(file.exists(DECISION_FILE))

read_gz_fread <- function(path) {
  gzip_bin <- Sys.which("gzip")
  if (!nzchar(gzip_bin)) {
    stop("gzip executable was not found.")
  }

  fread(
    cmd = paste(shQuote(gzip_bin), "-dc", shQuote(path)),
    showProgress = TRUE
  )
}

find_col <- function(nms, patterns, required = FALSE) {
  for (pat in patterns) {
    hit <- grep(pat, nms, ignore.case = TRUE, perl = TRUE, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }

  if (required) {
    stop(
      "Cannot identify required column. Patterns: ",
      paste(patterns, collapse = ", "),
      "\nAvailable columns: ",
      paste(nms, collapse = ", ")
    )
  }

  NA_character_
}

cat("Reading Step04R2 consensus table:\n", CLASS_FILE, "\n")
cls <- read_gz_fread(CLASS_FILE)

cat("\nConsensus dimensions:", nrow(cls), "rows x", ncol(cls), "columns\n")
cat("\nConsensus columns:\n")
print(data.table(column_index = seq_along(names(cls)), column_name = names(cls)))

fwrite(
  data.table(
    column_index = seq_along(names(cls)),
    column_name = names(cls),
    class = vapply(cls, function(x) paste(class(x), collapse = "/"), character(1)),
    n_unique = vapply(cls, uniqueN, integer(1))
  ),
  file.path(OUT_DIR, "Step04R2_column_inventory.tsv"),
  sep = "\t"
)

cell_col <- find_col(
  names(cls),
  c("^cell$", "^cell_id$", "^barcode$", "^cell_barcode$", "^nucleus$"),
  required = TRUE
)

cluster_col <- find_col(
  names(cls),
  c(
    "^original_integrated_cluster$",
    "^seurat_clusters$",
    "^cluster$",
    "original.*cluster",
    "integrated.*cluster"
  ),
  required = FALSE
)

status_col <- find_col(
  names(cls),
  c(
    "^malignancy_status$",
    "malignancy.*status",
    "consensus.*class",
    "final.*class"
  ),
  required = FALSE
)

label_regex <- paste(
  c(
    "normal",
    "muscle",
    "myocyte",
    "myoblast",
    "smooth",
    "skeletal",
    "fibro",
    "stromal",
    "mesench",
    "malignant",
    "uncertain",
    "endothel",
    "monocyte",
    "macroph",
    "lymph",
    "t[ _-]?cell",
    "b[ _-]?cell"
  ),
  collapse = "|"
)

character_cols <- names(cls)[
  vapply(
    cls,
    function(x) is.character(x) || is.factor(x),
    logical(1)
  )
]

label_hits <- list()

for (nm in character_cols) {
  tmp <- cls[, .N, by = nm]
  setnames(tmp, nm, "value")
  tmp[, value := as.character(value)]
  tmp <- tmp[
    !is.na(value) &
      nzchar(value) &
      grepl(label_regex, value, ignore.case = TRUE, perl = TRUE)
  ]

  if (nrow(tmp) > 0) {
    tmp[, source_column := nm]
    setcolorder(tmp, c("source_column", "value", "N"))
    label_hits[[nm]] <- tmp
  }
}

label_hit_dt <- rbindlist(label_hits, fill = TRUE)

if (nrow(label_hit_dt) == 0) {
  label_hit_dt <- data.table(
    source_column = character(),
    value = character(),
    N = integer()
  )
}

setorder(label_hit_dt, source_column, -N, value)

fwrite(
  label_hit_dt,
  file.path(OUT_DIR, "Step04R2_relevant_label_counts.tsv"),
  sep = "\t"
)

cat("\nRelevant consensus labels:\n")
print(label_hit_dt)

# Summarize all low-cardinality categorical columns.
categorical_summary <- list()

for (nm in character_cols) {
  n_unique <- uniqueN(cls[[nm]])

  if (n_unique <= 100) {
    tmp <- cls[, .N, by = nm]
    setnames(tmp, nm, "value")
    tmp[, `:=`(
      source_column = nm,
      value = as.character(value)
    )]
    setcolorder(tmp, c("source_column", "value", "N"))
    categorical_summary[[nm]] <- tmp
  }
}

categorical_dt <- rbindlist(categorical_summary, fill = TRUE)
setorder(categorical_dt, source_column, -N, value)

fwrite(
  categorical_dt,
  file.path(OUT_DIR, "Step04R2_all_low_cardinality_label_counts.tsv"),
  sep = "\t"
)

# Cluster-label summary from consensus table.
if (!is.na(cluster_col)) {
  label_cols <- unique(c(
    cluster_col,
    status_col,
    names(cls)[
      grepl(
        "label|annotation|cell.?type|identity|class|lineage|malignan",
        names(cls),
        ignore.case = TRUE,
        perl = TRUE
      )
    ]
  ))

  label_cols <- label_cols[
    !is.na(label_cols) &
      label_cols %in% names(cls)
  ]

  cluster_label_summary <- cls[
    ,
    .N,
    by = label_cols
  ]

  setorder(cluster_label_summary, get(cluster_col), -N)

  fwrite(
    cluster_label_summary,
    file.path(OUT_DIR, "Step04R2_cluster_label_composition.tsv.gz"),
    sep = "\t"
  )
} else {
  warning("No cluster column was identified in the consensus table.")
}

cat("\nReading Step04C2 review table:\n", REVIEW_FILE, "\n")
review <- fread(REVIEW_FILE)

cat("\nReview-table columns:\n")
print(names(review))

review_cluster_col <- find_col(
  names(review),
  c(
    "^original_integrated_cluster$",
    "^seurat_clusters$",
    "^cluster$"
  ),
  required = TRUE
)

review[, audit_cluster := as.character(get(review_cluster_col))]

cat("\nReading Step04D decision table:\n", DECISION_FILE, "\n")
decision <- fread(DECISION_FILE)

decision_cluster_col <- find_col(
  names(decision),
  c(
    "^original_integrated_cluster$",
    "^seurat_clusters$",
    "^cluster$"
  ),
  required = TRUE
)

decision[, audit_cluster := as.character(get(decision_cluster_col))]

decision_keep <- unique(c(
  "audit_cluster",
  names(decision)[
    grepl(
      "malignan|reason|CNV|SingleR|annotation|label|cluster",
      names(decision),
      ignore.case = TRUE,
      perl = TRUE
    )
  ]
))

decision_keep <- decision_keep[decision_keep %in% names(decision)]

merged <- merge(
  review,
  unique(decision[, ..decision_keep]),
  by = "audit_cluster",
  all.x = TRUE,
  suffixes = c("_review", "_decision")
)

score_col <- find_col(
  names(merged),
  c("^normal_muscle_score$", "normal.*muscle.*score"),
  required = FALSE
)

malignant_score_col <- find_col(
  names(merged),
  c("^malignant_myocyte_score$", "malignant.*myocyte.*score"),
  required = FALSE
)

cnv_col <- find_col(
  names(merged),
  c("^median_CNV_score$", "median.*CNV"),
  required = FALSE
)

fibro_col <- find_col(
  names(merged),
  c("^fibroblast_score$", "fibroblast.*score"),
  required = FALSE
)

if (!is.na(score_col)) {
  setorderv(
    merged,
    cols = c(
      score_col,
      malignant_score_col,
      cnv_col,
      fibro_col
    )[!is.na(c(
      score_col,
      malignant_score_col,
      cnv_col,
      fibro_col
    ))],
    order = c(
      -1L,
      rep(1L, sum(!is.na(c(
        malignant_score_col,
        cnv_col,
        fibro_col
      ))))
    ),
    na.last = TRUE
  )
}

fwrite(
  merged,
  file.path(OUT_DIR, "cluster_control_evidence_merged.tsv"),
  sep = "\t"
)

display_cols <- unique(c(
  "audit_cluster",
  "n_nuclei",
  "normal_muscle_score",
  "malignant_myocyte_score",
  "fibroblast_score",
  "immune_endothelial_score",
  "median_CNV_score",
  "mean_CNV_score",
  "TNNT2",
  "NEB",
  "MEF2C",
  "MYOG",
  "MYH3",
  "PAX3",
  "PAX7",
  "MEOX2",
  "MYF5",
  "malignancy_status",
  "malignancy_reason"
))

display_cols <- display_cols[display_cols %in% names(merged)]

cat("\nCluster evidence ranked for manual review:\n")
print(merged[, ..display_cols])

writeLines(
  c(
    "Interpretation rules",
    "",
    "1. Do not designate a cluster as normal-muscle control from one marker alone.",
    "2. A credible internal normal-muscle-like control should have:",
    "   - high TNNT2/NEB and broader mature-muscle score;",
    "   - low MEF2C/MYOG/MYH3 and low early-RMS marker score;",
    "   - low inferCNV signal;",
    "   - no immune, endothelial or fibroblast-dominant annotation;",
    "   - representation in multiple patient samples;",
    "   - sufficient EGFR and ERBB2 detection.",
    "3. If no cluster satisfies these criteria, report that the dataset lacks a",
    "   defensible internal normal-muscle control.",
    "4. In that case, use lineage-specific non-malignant controls (for example,",
    "   fibroblast/stromal or endothelial) as separate sensitivity analyses,",
    "   and do not call them normal muscle."
  ),
  file.path(OUT_DIR, "manual_review_rules.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "sessionInfo.txt")
)

cat("\nAudit complete.\n")
cat("Output directory:\n", OUT_DIR, "\n")

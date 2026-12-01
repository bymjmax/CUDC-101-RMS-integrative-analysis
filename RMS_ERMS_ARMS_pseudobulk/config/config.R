# Relative paths are resolved from the directory containing run_pipeline.R.
config <- list(
  counts = "data/pseudobulk_counts.rds",
  metadata = "data/sample_metadata.tsv",
  seurat_object = "data/upstream/patient_snRNA_18samples_Step04B_inferCNV_score_added.rds",
  classification = "data/upstream/Step04R2_cell_level_consensus_classification.tsv.gz",
  output = "results",
  font = "Arial",
  seed = 20261128L
)

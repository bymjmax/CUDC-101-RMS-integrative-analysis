#!/usr/bin/env bash
set -euo pipefail

SCRIPT_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=/dev/null
source "${SCRIPT_HOME}/config.env"

mkdir -p "${LOG_DIR}"

run_step() {
  local step_name="$1"
  shift
  local log_file="${LOG_DIR}/${step_name}.log"

  echo
  echo "============================================================"
  echo "Running ${step_name}"
  echo "Log: ${log_file}"
  echo "============================================================"

  "$@" > "${log_file}" 2>&1
  tail -40 "${log_file}"
}

require_file() {
  local f="$1"
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: required output missing: ${f}" >&2
    exit 1
  fi
}

if [[ "${RUN_PREPARE:-1}" == "1" ]]; then
  run_step "00_prepare_project" \
    bash "${SCRIPT_HOME}/00_prepare_project.sh"
else
  echo "Skipping Step 00 because RUN_PREPARE=${RUN_PREPARE}."
fi

require_file "${DATA_DIR}/input/patient_snRNA_18samples_Step04B_inferCNV_score_added.rds"
require_file "${DATA_DIR}/input/Step04R2_cell_level_consensus_classification.tsv.gz"

run_step "01_define_internal_reference_and_match_malignant" \
  "${RSCRIPT}" "${SCRIPT_HOME}/01_define_internal_reference_and_match_malignant.R"

require_file "${RESULT_DIR}/01_control_definition/objects/normal_muscle_control_matched.rds"
require_file "${RESULT_DIR}/01_control_definition/objects/malignant_matched.rds"
require_file "${RESULT_DIR}/01_control_definition/tables/EGFR_ERBB2_target_detection_QC.tsv"

if [[ "${RUN_MARKER_QC:-1}" == "1" ]]; then
  run_step "01B_recompute_marker_QC" \
    "${RSCRIPT}" "${SCRIPT_HOME}/01B_recompute_marker_QC.R"
fi

run_step "02_prepare_common_gene_inputs" \
  "${RSCRIPT}" "${SCRIPT_HOME}/02_prepare_common_gene_inputs.R"

require_file "${RESULT_DIR}/02_common_inputs/matrices/normal_muscle_control_counts_common.rds"
require_file "${RESULT_DIR}/02_common_inputs/matrices/malignant_matched_counts_common.rds"

if [[ "${RUN_MATRIX_VALIDATION:-1}" == "1" ]]; then
  run_step "02B_validate_and_rebuild_common_normalized_matrices" \
    "${RSCRIPT}" "${SCRIPT_HOME}/02B_validate_and_rebuild_common_normalized_matrices.R"
fi

require_file "${RESULT_DIR}/02_common_inputs/matrices/normal_muscle_control_log_normalized_common.rds"
require_file "${RESULT_DIR}/02_common_inputs/matrices/malignant_matched_log_normalized_common.rds"

# Run sequentially to avoid simultaneous high-memory network construction.
run_step "03_malignant_matched_KO_OE" \
  "${RSCRIPT}" "${SCRIPT_HOME}/03_run_context_KO_OE.R" malignant_matched

require_file "${RESULT_DIR}/03_context_perturbations/malignant_matched/tables/replicate_stability_summary.tsv.gz"

run_step "03_lowCNV_internal_reference_KO_OE" \
  "${RSCRIPT}" "${SCRIPT_HOME}/03_run_context_KO_OE.R" normal_muscle_control

require_file "${RESULT_DIR}/03_context_perturbations/normal_muscle_control/tables/replicate_stability_summary.tsv.gz"

run_step "04_compare_contexts_and_plot" \
  "${RSCRIPT}" "${SCRIPT_HOME}/04_compare_contexts_and_plot.R"

require_file "${RESULT_DIR}/04_context_comparison/tables/context_comparison_method.tsv"
require_file "${RESULT_DIR}/04_context_comparison/tables/context_correlation_summary.tsv"

echo
echo "============================================================"
echo "All formal sensitivity-analysis steps completed."
echo "Results: ${RESULT_DIR}"
echo "Logs   : ${LOG_DIR}"
echo "============================================================"

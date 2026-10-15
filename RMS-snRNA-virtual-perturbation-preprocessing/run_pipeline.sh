#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export RMS_REPO_ROOT="${RMS_REPO_ROOT:-${REPO_ROOT}}"
R_BIN="${R_BIN:-Rscript}"
START_STEP="${START_STEP:-0}"
END_STEP="${END_STEP:-11}"
RESULTS_DIR="${RMS_RESULTS_DIR:-${REPO_ROOT}/results}"
LOG_DIR="${RESULTS_DIR}/05_logs"
mkdir -p "${LOG_DIR}"

steps=(
  "00_preflight.R"
  "01_import_qc.R"
  "02_select_patient_snrna.R"
  "03_integrate_patient_snrna.R"
  "04_annotate_clusters_singleR.R"
  "05_run_infercnv.R"
  "06_extract_infercnv_score.R"
  "07_define_malignant_nuclei.R"
  "08_reintegrate_malignant_nuclei.R"
  "09_attach_developmental_states.R"
  "10_prepare_balanced_inputs.R"
  "11_prepare_grn_inputs.R"
)

for index in "${!steps[@]}"; do
  if (( index < START_STEP || index > END_STEP )); then
    continue
  fi
  script="${steps[$index]}"
  log="${LOG_DIR}/${script%.R}.log"
  echo "[$(date -u +'%Y-%m-%dT%H:%M:%SZ')] START ${script}"
  "${R_BIN}" "${REPO_ROOT}/scripts/${script}" 2>&1 | tee "${log}"
  echo "[$(date -u +'%Y-%m-%dT%H:%M:%SZ')] DONE  ${script}"
done


#!/usr/bin/env bash
set -euo pipefail
SCRIPT_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_HOME}/config.env"

echo "Project root : ${PROJECT_ROOT}"
echo "Rscript      : ${RSCRIPT}"

for f in \
  01_define_internal_reference_and_match_malignant.R \
  01B_recompute_marker_QC.R \
  02_prepare_common_gene_inputs.R \
  02B_validate_and_rebuild_common_normalized_matrices.R \
  03_run_context_KO_OE.R \
  04_compare_contexts_and_plot.R
do
  [[ -f "${SCRIPT_HOME}/${f}" ]] || {
    echo "Missing script: ${f}" >&2
    exit 1
  }
done

[[ -x "${RSCRIPT}" ]] || {
  echo "Rscript is not executable: ${RSCRIPT}" >&2
  exit 1
}

"${RSCRIPT}" -e '
files <- commandArgs(trailingOnly = TRUE)
for (f in files) {
  parse(file = f)
  cat("R syntax passed:", f, "\n")
}
' --args \
  "${SCRIPT_HOME}/01_define_internal_reference_and_match_malignant.R" \
  "${SCRIPT_HOME}/01B_recompute_marker_QC.R" \
  "${SCRIPT_HOME}/02_prepare_common_gene_inputs.R" \
  "${SCRIPT_HOME}/02B_validate_and_rebuild_common_normalized_matrices.R" \
  "${SCRIPT_HOME}/03_run_context_KO_OE.R" \
  "${SCRIPT_HOME}/04_compare_contexts_and_plot.R"

echo "Static script checks completed."

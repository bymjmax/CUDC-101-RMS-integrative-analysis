#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# 00_prepare_project_dual_root.sh
#
# Search required inputs in BOTH:
#   1) /mnt/sda/Public/Project/0_TeamMember/Weixin/BYH_scRNA_analysis/
#   2) /mnt/sda/Public/Project/0_TeamMember/yuhui/
#
# The destination project itself is excluded from the second search root.
#
# Compatibility:
#   - Does not use `mapfile -d` or `readarray -d`
#   - Compatible with older Bash versions
#
# Duplicate handling:
#   - If multiple copies have the same SHA-256, the first one is used.
#   - If multiple copies have different SHA-256 values, the script stops and
#     writes all candidates to the search report for manual review.
# =============================================================================

SCRIPT_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=/dev/null
source "${SCRIPT_HOME}/config.env"

SEARCH_ROOT_1="/mnt/sda/Public/Project/0_TeamMember/Weixin/BYH_scRNA_analysis"
SEARCH_ROOT_2="/mnt/sda/Public/Project/0_TeamMember/yuhui"
EXCLUDE_ROOT="/mnt/sda/Public/Project/0_TeamMember/yuhui/20260714 scTenifoldKnk_control"

mkdir -p \
  "${DATA_DIR}/input" \
  "${DATA_DIR}/source_scripts" \
  "${RESULT_DIR}" \
  "${SCRIPT_DIR}" \
  "${LOG_DIR}"

REPORT="${DATA_DIR}/required_file_search_report.tsv"
printf "status\tfilename\tselected_path\tcandidate_path\tbytes\tsha256\n" > "${REPORT}"

copy_file() {
  local src="$1"
  local dst="$2"

  if [[ ! -f "${src}" ]]; then
    echo "ERROR: source file does not exist: ${src}" >&2
    return 1
  fi

  if command -v rsync >/dev/null 2>&1; then
    rsync -a --checksum --info=progress2 "${src}" "${dst}"
  else
    cp -p "${src}" "${dst}"
  fi
}

file_sha256() {
  local f="$1"
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "${f}" | awk '{print $1}'
  else
    printf '%s\n' "sha256sum_unavailable"
  fi
}

append_candidate_report() {
  local status="$1"
  local filename="$2"
  local selected="$3"
  local candidate="$4"
  local bytes
  local sha

  bytes="$(stat -c '%s' "${candidate}")"
  sha="$(file_sha256 "${candidate}")"

  printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
    "${status}" \
    "${filename}" \
    "${selected}" \
    "${candidate}" \
    "${bytes}" \
    "${sha}" \
    >> "${REPORT}"
}

find_candidates() {
  local filename="$1"
  local outfile="$2"

  : > "${outfile}"

  if [[ -d "${SEARCH_ROOT_1}" ]]; then
    find "${SEARCH_ROOT_1}" \
      -type f \
      -name "${filename}" \
      -print 2>/dev/null \
      | LC_ALL=C sort \
      >> "${outfile}"
  fi

  if [[ -d "${SEARCH_ROOT_2}" ]]; then
    find "${SEARCH_ROOT_2}" \
      -path "${EXCLUDE_ROOT}" -prune -o \
      -type f \
      -name "${filename}" \
      -print 2>/dev/null \
      | LC_ALL=C sort \
      >> "${outfile}"
  fi

  # Preserve search-root priority while removing exact duplicate paths.
  awk '!seen[$0]++' "${outfile}" > "${outfile}.dedup"
  mv "${outfile}.dedup" "${outfile}"
}

resolve_required() {
  local filename="$1"
  local tmp
  local count
  local selected
  local sha_tmp
  local unique_hashes

  tmp="$(mktemp)"
  sha_tmp="$(mktemp)"

  find_candidates "${filename}" "${tmp}"
  count="$(wc -l < "${tmp}" | tr -d '[:space:]')"

  if [[ "${count}" -eq 0 ]]; then
    printf "missing\t%s\t\t\t\t\n" "${filename}" >> "${REPORT}"
    echo "ERROR: required file not found in either search root: ${filename}" >&2
    rm -f "${tmp}" "${sha_tmp}"
    return 1
  fi

  selected="$(sed -n '1p' "${tmp}")"

  while IFS= read -r candidate; do
    [[ -n "${candidate}" ]] || continue
    printf "%s\t%s\n" \
      "$(file_sha256 "${candidate}")" \
      "${candidate}" \
      >> "${sha_tmp}"
  done < "${tmp}"

  unique_hashes="$(
    cut -f1 "${sha_tmp}" \
      | LC_ALL=C sort -u \
      | wc -l \
      | tr -d '[:space:]'
  )"

  if [[ "${count}" -gt 1 && "${unique_hashes}" -gt 1 ]]; then
    echo "ERROR: multiple non-identical copies found for ${filename}:" >&2
    cat "${sha_tmp}" >&2

    while IFS= read -r candidate; do
      [[ -n "${candidate}" ]] || continue
      append_candidate_report \
        "conflicting_duplicate" \
        "${filename}" \
        "" \
        "${candidate}"
    done < "${tmp}"

    rm -f "${tmp}" "${sha_tmp}"
    return 1
  fi

  if [[ "${count}" -gt 1 ]]; then
    echo "Multiple identical copies found for ${filename}; using:"
    echo "  ${selected}"

    while IFS= read -r candidate; do
      [[ -n "${candidate}" ]] || continue
      append_candidate_report \
        "identical_duplicate" \
        "${filename}" \
        "${selected}" \
        "${candidate}"
    done < "${tmp}"
  else
    append_candidate_report \
      "selected" \
      "${filename}" \
      "${selected}" \
      "${selected}"
  fi

  printf '%s\n' "${selected}"

  rm -f "${tmp}" "${sha_tmp}"
}

resolve_optional() {
  local filename="$1"
  local tmp
  local count
  local selected

  tmp="$(mktemp)"
  find_candidates "${filename}" "${tmp}"
  count="$(wc -l < "${tmp}" | tr -d '[:space:]')"

  if [[ "${count}" -eq 0 ]]; then
    printf "optional_missing\t%s\t\t\t\t\n" "${filename}" >> "${REPORT}"
    rm -f "${tmp}"
    return 0
  fi

  selected="$(sed -n '1p' "${tmp}")"

  while IFS= read -r candidate; do
    [[ -n "${candidate}" ]] || continue
    append_candidate_report \
      "optional_candidate" \
      "${filename}" \
      "${selected}" \
      "${candidate}"
  done < "${tmp}"

  printf '%s\n' "${selected}"
  rm -f "${tmp}"
}

echo "Searching required files in:"
echo "  1. ${SEARCH_ROOT_1}"
echo "  2. ${SEARCH_ROOT_2}"
echo "Excluding:"
echo "  ${EXCLUDE_ROOT}"
echo

STEP04B_SRC="$(
  resolve_required \
    "patient_snRNA_18samples_Step04B_inferCNV_score_added.rds"
)"

CONSENSUS_SRC="$(
  resolve_required \
    "Step04R2_cell_level_consensus_classification.tsv.gz"
)"

echo
echo "Selected required files:"
echo "  Step04B object : ${STEP04B_SRC}"
echo "  Consensus table: ${CONSENSUS_SRC}"
echo

echo "Copying Step04B object..."
copy_file \
  "${STEP04B_SRC}" \
  "${DATA_DIR}/input/patient_snRNA_18samples_Step04B_inferCNV_score_added.rds"

echo "Copying consensus table..."
copy_file \
  "${CONSENSUS_SRC}" \
  "${DATA_DIR}/input/Step04R2_cell_level_consensus_classification.tsv.gz"

# Optional review/provenance files.
for filename in \
  "patient_snRNA_18samples_Step04D_malignancy_status_added.rds" \
  "patient_snRNA_Step04C2_original_cluster_normal_muscle_CNV_review.tsv" \
  "patient_snRNA_Step04D_cluster_malignancy_decision.tsv"
do
  optional_src="$(resolve_optional "${filename}" || true)"
  if [[ -n "${optional_src}" && -f "${optional_src}" ]]; then
    echo "Copying optional review file:"
    echo "  ${optional_src}"
    copy_file "${optional_src}" "${DATA_DIR}/input/${filename}"
  else
    echo "Optional review file not found: ${filename}"
  fi
done

# Optional source scripts for provenance.
for filename in \
  "RMS_step04C2_validate_normal_muscle_and_trace.R" \
  "RMS_step04D_define_malignancy_status.R" \
  "RMS_step07G_EGFR_ERBB2_single_double_KO_COMMON_INPUT_COMPLETE.r"
do
  optional_src="$(resolve_optional "${filename}" || true)"
  if [[ -n "${optional_src}" && -f "${optional_src}" ]]; then
    echo "Copying source script:"
    echo "  ${optional_src}"
    copy_file "${optional_src}" "${DATA_DIR}/source_scripts/${filename}"
  else
    echo "Optional source script not found: ${filename}"
  fi
done

# Final copied-file manifest.
MANIFEST="${DATA_DIR}/source_manifest.tsv"
printf "copied_name\tselected_source_path\tbytes\tsha256\tcopied_at\n" > "${MANIFEST}"

for f in "${DATA_DIR}/input/"*; do
  [[ -f "${f}" ]] || continue

  name="$(basename "${f}")"
  bytes="$(stat -c '%s' "${f}")"
  sha="$(file_sha256 "${f}")"

  case "${name}" in
    patient_snRNA_18samples_Step04B_inferCNV_score_added.rds)
      source_path="${STEP04B_SRC}"
      ;;
    Step04R2_cell_level_consensus_classification.tsv.gz)
      source_path="${CONSENSUS_SRC}"
      ;;
    *)
      source_path="$(
        awk -F '\t' -v fn="${name}" \
          '$2 == fn && $3 != "" {print $3; exit}' \
          "${REPORT}"
      )"
      ;;
  esac

  printf "%s\t%s\t%s\t%s\t%s\n" \
    "${name}" \
    "${source_path}" \
    "${bytes}" \
    "${sha}" \
    "$(date '+%Y-%m-%dT%H:%M:%S%z')" \
    >> "${MANIFEST}"
done

cp -f "${SCRIPT_HOME}/config.env" "${DATA_DIR}/config_used.env"

echo
echo "Project preparation complete."
echo "Input directory : ${DATA_DIR}/input"
echo "Search report   : ${REPORT}"
echo "Copy manifest   : ${MANIFEST}"
echo
echo "Copied files:"
ls -lh "${DATA_DIR}/input"

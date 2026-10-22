#!/usr/bin/env bash
set -euo pipefail

# Main original methods are copied unchanged. Plotting scripts have only a
# PROJECT_DIR environment override; their default server path is identical.
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ -f "$REPO_DIR/config/env.local" ]]; then
  # shellcheck source=/dev/null
  source "$REPO_DIR/config/env.local"
fi
: "${PROJECT_DIR:=/mnt/sda/Public/Project/0_TeamMember/yuhui/20260703 data}"
: "${RSCRIPT:=/home/yuhui.bai/miniconda3/envs/infercnv_env/bin/Rscript}"
: "${FIG4_INPUT_RDS:=${PROJECT_DIR}/scTenifoldKnk/data/patient_snRNA_18samples_Step04D_perturbation_slim_grouped.rds}"
: "${FIG4_OUT_DIR:=${PROJECT_DIR}/scTenifoldKnk/result/Figure4_developmental_KO_OE}"
: "${FIG4_CONTEXTS:=All_malignant Mesoderm_like Progenitor_myoblast Myocyte_myotube Late_myocyte}"
: "${FIG4_MODE:=both}"
export PROJECT_DIR RSCRIPT FIG4_INPUT_RDS FIG4_OUT_DIR FIG4_CONTEXTS FIG4_MODE

if [[ ! -x "$RSCRIPT" ]]; then
  if ! command -v "$RSCRIPT" > /dev/null 2>&1; then
    echo "ERROR: Rscript not available: $RSCRIPT" >&2; exit 1
  fi
fi
if [[ ! -f "$FIG4_INPUT_RDS" && "${1:-all}" != figures ]]; then
  echo "ERROR: Step04D input missing: $FIG4_INPUT_RDS" >&2; exit 1
fi

LOG_DIR="${FIG4_OUT_DIR}/logs_original_code_github"
mkdir -p "$LOG_DIR"
run_step() {
  local code="$1"; shift
  local name="${code%.R}"
  name="${name##*/}"
  echo "[RUN] $name $*"
  "$RSCRIPT" "$REPO_DIR/$code" "$@" > "$LOG_DIR/${name}_${1:-run}.log" 2>&1 || {
    echo "[ERROR] Step $name failed; see $LOG_DIR/${name}_${1:-run}.log" >&2
    return 1
  }
  echo "[OK]  $name"
}
run_core() {
  run_step scripts/core/00_check_Figure4_inputs.R
  run_step scripts/core/01_build_Figure4_developmental_state_and_inputs.R
  local ctx file
  for ctx in $FIG4_CONTEXTS; do
    file="${FIG4_OUT_DIR}/07_virtual_perturbation/inputs/${ctx}_balanced_Seurat_object.rds"
    if [[ -f "$file" ]]; then
      run_step scripts/core/02_run_Figure4_KO_OE_common_network_v4_OE_dimnames_fixed.R "$ctx" "$FIG4_MODE"
    else
      echo "[SKIP] Context object missing, as in original runner: $ctx"
    fi
  done
  run_step scripts/core/03_Figure4_pathway_summary_KO_OE.R
}
run_figures() {
  run_step scripts/figures/11_make_Figure4_All_malignant_article_style_FINAL_ranked_enrichment.R
  run_step scripts/figures/13_make_Figure4_S5_matched_to_17_ranked_enrichment.R
  run_step scripts/figures/23_make_Figure4_S5_matched_to_17_raw_volcano_axes_v2.R
  run_step scripts/figures/37_redraw_Figure4E_S5D_top10_top20_replace_combined_fixed.R
}
case "${1:-all}" in
  all) run_core; run_figures ;;
  core) run_core ;;
  figures) run_figures ;;
  *) echo "Usage: bash scripts/run_pipeline.sh [all|core|figures]" >&2; exit 2 ;;
esac
printf '\n[DONE] Output: %s\n' "$FIG4_OUT_DIR"

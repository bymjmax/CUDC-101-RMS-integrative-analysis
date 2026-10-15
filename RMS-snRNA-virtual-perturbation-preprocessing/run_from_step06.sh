#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export RMS_REPO_ROOT="${RMS_REPO_ROOT:-${REPO_ROOT}}"

if [[ -z "${RMS_DEVELOPMENTAL_RDS:-}" && -z "${RMS_DEVELOPMENTAL_ANNOTATIONS:-}" ]]; then
  echo "Set RMS_DEVELOPMENTAL_RDS or RMS_DEVELOPMENTAL_ANNOTATIONS before running." >&2
  exit 2
fi

START_STEP=9 END_STEP=11 bash "${REPO_ROOT}/run_pipeline.sh"


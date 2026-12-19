#!/usr/bin/env sh
# ============================================================================
# run_all.sh — one-shot check for release v1.2.1.
#
# Order: the manuscript assertions over the result tables, then the repository
# hygiene check. Any failing assertion exits non-zero.
#
# data/ and results/ are NOT tracked (code-only release; see README). This
# script needs results/, the per-sample tables under results/ that the
# deconvolution branch (scripts/01_analysis/deconv/) and the figure-input
# scripts (scripts/01_analysis/fig_inputs/) write. To rebuild them:
#
#   export LPS_DATA_ROOT="$PWD"      # holds data/ and results/
#   export LPS_WORK_ROOT="$PWD"      # holds _work/ (single-cell inputs)
#   export LPS_FIG_ROOT="$PWD/scripts/02_figures"
#   # run the chain in the order of scripts/01_analysis/deconv/README.md
#
# Usage:  sh run_all.sh
# ============================================================================
set -eu

ROOT=$(cd "$(dirname "$0")" && pwd)
export LPS_ROOT="$ROOT"
cd "$ROOT"

echo "=============================================================="
echo "LipidScore_DDLPS — v1.2.1 checks"
echo "  repo root: $ROOT"
echo "=============================================================="

run() {
  echo
  echo "--------------------------------------------------------------"
  echo ">>> $*"
  echo "--------------------------------------------------------------"
  "$@"
}

# 1) manuscript assertions over results/ (L1 reported values, L2 design counts)
run python scripts/09_qc/assert_manuscript_numbers.py --root "$ROOT"

# 2) repository hygiene — nothing unpublished may be tracked
run python scripts/00_repo_hygiene/check_hygiene.py --root "$ROOT"

echo
echo "=============================================================="
echo "OK — all assertions passed"
echo "=============================================================="

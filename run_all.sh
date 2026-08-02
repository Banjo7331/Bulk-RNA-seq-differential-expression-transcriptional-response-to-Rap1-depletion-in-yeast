#!/usr/bin/env bash
# run_all.sh — thin convenience wrapper around the Snakemake workflow.
#
# The pipeline itself is defined declaratively in workflow/Snakefile. This
# script just (1) fetches the input data (not a Snakemake rule, since it is a
# one-off download) and (2) hands control to Snakemake, which builds the DAG,
# runs independent samples in parallel, and only re-runs what changed.
#
# Usage:
#   ./run_all.sh                 # test data, all cores
#   MODE=full ./run_all.sh       # full experiment (needs ENA/Ensembl access)
#   CORES=4 ./run_all.sh         # choose core count
set -euo pipefail
cd "$(dirname "$0")"
export MODE="${MODE:-full}"     # real full-size data by default; MODE=test for a quick smoke test
CORES="${CORES:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}"

echo "==> Fetching input data (MODE=$MODE)"
bash scripts/00_download_data.sh

echo "==> Running Snakemake workflow on $CORES cores"
snakemake -s workflow/Snakefile --cores "$CORES" -p

echo "==> Done. See results/ (tables) and results/figures/ (plots)."

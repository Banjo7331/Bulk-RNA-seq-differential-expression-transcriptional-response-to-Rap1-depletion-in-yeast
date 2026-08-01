#!/usr/bin/env bash
# run_all.sh — run the whole RNA-seq pipeline end to end.
#
#   0. download reference + reads   (test mode by default)
#   1. QC + adapter/quality trimming (cutadapt + custom QC)
#   2. salmon index + quantification
#   3. build gene-level count matrix
#   4. differential expression + figures (pydeseq2)
#
# Usage:  ./run_all.sh            (test data, ~2 min)
#         MODE=full ./run_all.sh  (full experiment, needs ENA/Ensembl access)
set -euo pipefail
cd "$(dirname "$0")"
export MODE="${MODE:-test}"

echo "===================================================================="
echo " Rap1 depletion RNA-seq pipeline  (MODE=$MODE)"
echo "===================================================================="

t0=$(date +%s)
bash   scripts/00_download_data.sh
bash   scripts/01_qc_trim.sh
bash   scripts/02_index_quant.sh
python3 scripts/03_build_counts.py
python3 scripts/04_deseq2.py
t1=$(date +%s)

echo "===================================================================="
echo " DONE in $(( (t1 - t0) / 60 ))m $(( (t1 - t0) % 60 ))s"
echo " Results : results/gene_counts.csv, results/de_noInd_vs_ind2h.csv"
echo " Figures : results/figures/*.png"
echo "===================================================================="

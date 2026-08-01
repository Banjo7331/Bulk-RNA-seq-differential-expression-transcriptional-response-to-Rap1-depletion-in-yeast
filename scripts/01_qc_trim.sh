#!/usr/bin/env bash
# 01_qc_trim.sh — adapter/quality trimming (cutadapt) + before/after QC.
#
# WHAT & WHY, step by step:
#   1. QC the RAW reads (custom qc_metrics.py) so we have a baseline.
#   2. Trim with cutadapt:
#        -a / -A : Illumina TruSeq adapter on R1 / R2 (paired-end).
#                  Sequencers read into the adapter when a fragment is shorter
#                  than the read length; those adapter bases must be removed.
#        -q 20   : trim 3' bases with Phred quality < 20 (>1% error).
#        -m 20   : drop reads shorter than 20 nt after trimming (too short to map
#                  uniquely).
#   3. QC the TRIMMED reads so we can show the improvement.
#
# Reads the experiment design from samples.csv (columns: sample,srr,...).
set -euo pipefail
cd "$(dirname "$0")/.."          # project root

ADAPTER="AGATCGGAAGAGC"          # Illumina TruSeq universal adapter
mkdir -p data/trimmed qc

tail -n +2 samples.csv | while IFS=, read -r sample srr condition timepoint desc; do
    r1="data/${srr}_1.fastq.gz"
    r2="data/${srr}_2.fastq.gz"

    # --- QC raw ---
    python3 scripts/qc_metrics.py "$r1" --label "${sample}_R1" --stage raw --out qc

    # --- trim ---
    cutadapt \
        -a "$ADAPTER" -A "$ADAPTER" \
        -q 20 -m 20 \
        -j 2 \
        -o "data/trimmed/${sample}_1.trim.fastq.gz" \
        -p "data/trimmed/${sample}_2.trim.fastq.gz" \
        "$r1" "$r2" \
        > "qc/${sample}.cutadapt.log" 2>&1

    # --- QC trimmed ---
    python3 scripts/qc_metrics.py "data/trimmed/${sample}_1.trim.fastq.gz" \
        --label "${sample}_R1" --stage trimmed --out qc

    # pull one headline number out of the cutadapt log
    pass=$(grep -m1 "Pairs written" "qc/${sample}.cutadapt.log" || true)
    echo "  ${sample}: ${pass}"
done

echo "Done. QC JSONs and cutadapt logs are in qc/"

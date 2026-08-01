#!/usr/bin/env bash
# 02_index_quant.sh — build a salmon index and quantify every sample.
#
# WHY salmon (and what "quantification" means):
#   We need to know HOW MUCH each transcript is expressed in each sample.
#   Classic pipelines align every read to the genome (slow, RAM-heavy).
#   Salmon instead does "selective alignment" against the TRANSCRIPTOME:
#   for each read it figures out which transcript(s) it most likely came from,
#   then uses an EM algorithm to share reads that map to several transcripts.
#   Output per sample: quant.sf with, per transcript, the estimated read count
#   (NumReads) and a length-normalised abundance (TPM).
#
#   -l A            : let salmon auto-detect the library type (strandedness).
#   --validateMappings : selective alignment (more accurate mapping).
#   --gcBias        : model GC-dependent PCR bias (good practice for DE).
#   -p 2            : threads.
set -euo pipefail
cd "$(dirname "$0")/.."          # project root

# Prefer salmon on PATH (e.g. inside the Docker image); fall back to the local copy.
SALMON="$(command -v salmon || echo tools/salmon-latest_linux_x86_64/bin/salmon)"
INDEX="ref/salmon_index"
THREADS=2

# --- build index once ---
if [ ! -d "$INDEX" ]; then
    echo "Building salmon index..."
    "$SALMON" index -t ref/transcriptome.fasta -i "$INDEX" -k 31
fi

mkdir -p results/quant

# --- quantify each sample from the TRIMMED reads ---
tail -n +2 samples.csv | while IFS=, read -r sample srr condition timepoint desc; do
    r1="data/trimmed/${sample}_1.trim.fastq.gz"
    r2="data/trimmed/${sample}_2.trim.fastq.gz"
    out="results/quant/${sample}"
    "$SALMON" quant \
        -i "$INDEX" -l A \
        -1 "$r1" -2 "$r2" \
        -p "$THREADS" \
        --validateMappings --gcBias \
        -o "$out" > "results/quant/${sample}.salmon.log" 2>&1
    mr=$(grep -i "mapping rate" "$out/logs/salmon_quant.log" | tail -1 | grep -oE "[0-9.]+%")
    echo "  ${sample}: mapping rate ${mr}"
done

echo "Done. Per-sample quantifications in results/quant/<sample>/quant.sf"

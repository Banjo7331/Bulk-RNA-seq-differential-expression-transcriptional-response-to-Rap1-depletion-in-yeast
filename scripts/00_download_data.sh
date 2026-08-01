#!/usr/bin/env bash
# 00_download_data.sh — fetch the reference and the raw reads.
#
# This project ships with TWO data modes:
#
#   MODE = test  (default)
#     Small, real reads + a chromosome-I reference curated by nf-core, hosted on
#     GitHub. ~50k read-pairs per sample, ~50 MB total. The whole pipeline runs
#     in a couple of minutes. Perfect for CI and for learning.
#
#   MODE = full
#     The complete published libraries from GEO/SRA (study GSE110004) and the
#     full S. cerevisiae R64-1-1 transcriptome from Ensembl. Tens of millions of
#     reads; needs ~30-40 GB and an hour+ on a laptop. Use this for a
#     biologically definitive result. Requires network access to ENA + Ensembl
#     (open, no login).
#
# Usage:
#   scripts/00_download_data.sh            # test mode
#   MODE=full scripts/00_download_data.sh  # full mode (real experiment scale)
set -euo pipefail
cd "$(dirname "$0")/.."
MODE="${MODE:-test}"
mkdir -p data ref

if [ "$MODE" = "test" ]; then
    echo ">> TEST mode: pulling nf-core chromosome-I reference + subsampled reads from GitHub"
    REF="https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/reference"
    for f in transcriptome.fasta genome.fasta genes.gtf; do
        [ -s "ref/$f" ] || curl -sL -o "ref/$f" "$REF/$f"
    done
    BASE="https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004"
    tail -n +2 samples.csv | while IFS=, read -r sample srr rest; do
        for r in 1 2; do
            [ -s "data/${srr}_${r}.fastq.gz" ] || \
                curl -sL -o "data/${srr}_${r}.fastq.gz" "$BASE/${srr}_${r}.fastq.gz"
        done
        echo "   $sample ($srr) ready"
    done

elif [ "$MODE" = "full" ]; then
    echo ">> FULL mode: pulling the complete Ensembl transcriptome + full FASTQ from ENA"
    # Full S. cerevisiae cDNA (transcriptome) from Ensembl
    ENS="http://ftp.ensembl.org/pub/release-110/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz"
    if [ ! -s ref/transcriptome.fasta ]; then
        curl -L -o ref/transcriptome.fasta.gz "$ENS"
        gunzip -f ref/transcriptome.fasta.gz
    fi
    ENS_GTF="http://ftp.ensembl.org/pub/release-110/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.110.gtf.gz"
    if [ ! -s ref/genes.gtf ]; then
        curl -L -o ref/genes.gtf.gz "$ENS_GTF"
        gunzip -f ref/genes.gtf.gz
    fi
    # Full reads from ENA. ENA exposes direct FASTQ FTP links per run accession.
    tail -n +2 samples.csv | while IFS=, read -r sample srr rest; do
        p1=${srr:0:6}; sub="00${srr: -1}"
        url="https://ftp.sra.ebi.ac.uk/vol1/fastq/${p1}/${sub}/${srr}"
        for r in 1 2; do
            [ -s "data/${srr}_${r}.fastq.gz" ] || \
                curl -L -o "data/${srr}_${r}.fastq.gz" "${url}/${srr}_${r}.fastq.gz"
        done
        echo "   $sample ($srr) ready"
    done
else
    echo "Unknown MODE='$MODE' (use 'test' or 'full')"; exit 1
fi
echo "Download complete (MODE=$MODE)."

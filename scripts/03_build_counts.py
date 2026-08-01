#!/usr/bin/env python3
"""
03_build_counts.py — aggregate salmon transcript counts into a gene x sample
count matrix (the Python equivalent of R's tximport).

WHY aggregate to genes?
  Salmon estimates counts per *transcript*. Most differential-expression
  questions are asked at the *gene* level, and gene-level counts are
  statistically better behaved. So we sum the transcript counts belonging to
  each gene, using the transcript->gene map encoded in the GTF annotation.

Outputs (written to results/):
  gene_counts.csv   : rows = genes, columns = samples, values = raw counts
                      (rounded to integers, as DESeq2/pydeseq2 expect counts)
  gene_info.csv     : gene_id -> gene_name (biological names where available)
"""
import csv
import os
import re
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GTF = os.path.join(ROOT, "ref", "genes.gtf")
SAMPLES = os.path.join(ROOT, "samples.csv")
QUANT_DIR = os.path.join(ROOT, "results", "quant")
OUT_COUNTS = os.path.join(ROOT, "results", "gene_counts.csv")
OUT_INFO = os.path.join(ROOT, "results", "gene_info.csv")

attr_re = re.compile(r'(\w+) "([^"]+)"')


def parse_gtf(path):
    """Return tx2gene: transcript_id -> gene_id, and gene2name: gene_id -> name."""
    tx2gene, gene2name = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attrs = dict(attr_re.findall(fields[8]))
            gid = attrs.get("gene_id")
            tid = attrs.get("transcript_id")
            if gid and tid:
                tx2gene[tid] = gid
            if gid:
                gene2name[gid] = attrs.get("gene_name", gid)
    return tx2gene, gene2name


def read_samples(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def main():
    tx2gene, gene2name = parse_gtf(GTF)
    print(f"GTF: {len(tx2gene)} transcripts -> {len(set(tx2gene.values()))} genes")

    samples = read_samples(SAMPLES)
    # gene_counts[gene][sample] = summed NumReads
    gene_counts = defaultdict(lambda: defaultdict(float))
    all_genes = set()

    for s in samples:
        name = s["sample"]
        qf = os.path.join(QUANT_DIR, name, "quant.sf")
        with open(qf) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                tid = row["Name"]
                gid = tx2gene.get(tid, tid)   # fall back to transcript id
                cnt = float(row["NumReads"])
                gene_counts[gid][name] += cnt
                all_genes.add(gid)

    genes = sorted(all_genes)
    sample_names = [s["sample"] for s in samples]

    # write count matrix (integers)
    with open(OUT_COUNTS, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene_id"] + sample_names)
        for g in genes:
            row = [g] + [int(round(gene_counts[g][sn])) for sn in sample_names]
            w.writerow(row)

    with open(OUT_INFO, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene_id", "gene_name"])
        for g in genes:
            w.writerow([g, gene2name.get(g, g)])

    total = sum(int(round(gene_counts[g][sn])) for g in genes for sn in sample_names)
    print(f"Wrote {OUT_COUNTS}: {len(genes)} genes x {len(sample_names)} samples")
    print(f"Total assigned reads across matrix: {total:,}")


if __name__ == "__main__":
    main()

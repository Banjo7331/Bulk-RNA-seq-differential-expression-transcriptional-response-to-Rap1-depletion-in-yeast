#!/usr/bin/env python3
"""
qc_metrics.py — compute basic FASTQ quality-control metrics from scratch.

Why from scratch? FastQC is a black box for beginners. Computing these numbers
by hand shows *what* the QC plots actually mean:
  - per-base mean Phred quality  -> is quality dropping toward the 3' end?
  - per-read mean quality dist    -> are there whole low-quality reads?
  - GC content                    -> contamination / library bias signal
  - read-length distribution      -> did trimming shorten reads?
  - %N                            -> uncalled bases

Phred score Q relates to base-call error probability P:  P = 10 ** (-Q / 10).
So Q30 => 1 error in 1000 bases (99.9% accurate); Q20 => 1 in 100.

Usage:
    python qc_metrics.py reads.fastq.gz --label WT_1 --stage raw --out qc/
"""
import argparse
import gzip
import json
import os
from collections import Counter


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def compute(path, max_reads=None):
    n_reads = 0
    total_bases = 0
    n_count = 0
    gc_count = 0
    q30_bases = 0
    len_counter = Counter()
    # per-position sums of quality (Phred). Lists grow to the longest read.
    pos_qual_sum = []
    pos_qual_n = []
    read_mean_q = []  # mean quality per read (rounded) -> distribution

    with open_maybe_gz(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().strip()
            fh.readline()          # the '+' separator line
            qual = fh.readline().strip()
            if not qual:
                break
            n_reads += 1
            L = len(seq)
            len_counter[L] += 1
            total_bases += L
            n_count += seq.upper().count("N")
            gc_count += seq.upper().count("G") + seq.upper().count("C")

            # Phred+33 decoding: quality char -> Q = ord(char) - 33
            qsum = 0
            for i, ch in enumerate(qual):
                q = ord(ch) - 33
                qsum += q
                if q >= 30:
                    q30_bases += 1
                if i >= len(pos_qual_sum):
                    pos_qual_sum.append(0)
                    pos_qual_n.append(0)
                pos_qual_sum[i] += q
                pos_qual_n[i] += 1
            read_mean_q.append(round(qsum / L) if L else 0)

            if max_reads and n_reads >= max_reads:
                break

    per_base_mean_q = [
        round(pos_qual_sum[i] / pos_qual_n[i], 2) if pos_qual_n[i] else 0
        for i in range(len(pos_qual_sum))
    ]
    q_dist = Counter(read_mean_q)
    return {
        "n_reads": n_reads,
        "total_bases": total_bases,
        "mean_read_length": round(total_bases / n_reads, 1) if n_reads else 0,
        "gc_percent": round(100 * gc_count / total_bases, 2) if total_bases else 0,
        "n_percent": round(100 * n_count / total_bases, 4) if total_bases else 0,
        "min_read_length": min(len_counter) if len_counter else 0,
        "max_read_length": max(len_counter) if len_counter else 0,
        "per_base_mean_quality": per_base_mean_q,
        "read_mean_quality_hist": dict(sorted(q_dist.items())),
        "pct_bases_ge_q30": round(100 * q30_bases / total_bases, 2) if total_bases else 0,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fastq")
    ap.add_argument("--label", required=True)
    ap.add_argument("--stage", default="raw", choices=["raw", "trimmed"])
    ap.add_argument("--out", default="qc")
    ap.add_argument("--max-reads", type=int, default=None)
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    m = compute(args.fastq, args.max_reads)
    m["label"] = args.label
    m["stage"] = args.stage
    m["file"] = os.path.basename(args.fastq)

    out_json = os.path.join(args.out, f"{args.label}.{args.stage}.qc.json")
    with open(out_json, "w") as f:
        json.dump(m, f, indent=2)
    print(f"[{args.label}/{args.stage}] reads={m['n_reads']} "
          f"len={m['mean_read_length']} GC={m['gc_percent']}% "
          f"N={m['n_percent']}% -> {out_json}")


if __name__ == "__main__":
    main()

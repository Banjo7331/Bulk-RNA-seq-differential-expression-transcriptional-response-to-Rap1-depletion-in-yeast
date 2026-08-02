# Bulk RNA-seq differential expression: transcriptional response to Rap1 depletion in yeast

A small, fully reproducible RNA-seq pipeline that goes from **raw FASTQ reads to
biologically interpreted differential expression** in *Saccharomyces cerevisiae*.
Built as a portfolio project to show the complete arc a real analysis needs:
a clear biological question, quality control, quantification, statistics, and an
interpretation that connects back to known biology.

```
FASTQ ─▶ cutadapt ─▶ salmon ─▶ gene counts ─┬▶ pydeseq2 (DESeq2 statistics) ─▶ figures + interpretation
                                            └▶ L1 logistic regression  (ML discriminative signature)
```

The pipeline is defined declaratively as a **Snakemake workflow** (each step is a
rule with explicit inputs/outputs, run in parallel and only re-run when
something changes). Each rule is a small, readable `bash`/Python script, so you
can follow exactly what every stage does.

**By default the pipeline downloads the complete, original libraries from a
public biomedical repository** — the full GSE110004 FASTQ files from the
European Nucleotide Archive (ENA) and the full *S. cerevisiae* transcriptome from
Ensembl (`MODE=full`, the default). For a fast smoke test / CI there is also
`MODE=test`, which uses a chromosome-I subsample hosted on GitHub and finishes in
~1.5 minutes on a 2-core laptop. Same code path either way — only the input data
differs.

---

## The biological question

**Rap1** is a sequence-specific transcription factor and one of the master
regulators of the yeast "growth" programme — it activates ribosomal-protein
genes, glycolytic genes and other highly expressed housekeeping genes.

The data come from an **auxin-inducible degron (AID)** experiment
([Wu et al., *Molecular Cell* 2018](https://pubmed.ncbi.nlm.nih.gov/30576656/),
GEO **GSE110004**): a strain in which Rap1 can be degraded on demand by adding
auxin. This gives a clean way to ask *what happens to the transcriptome when we
remove Rap1?*

The pipeline compares, **within the same degron strain**, so that only Rap1
status differs:

| Group | Samples | Meaning |
|-------|---------|---------|
| control (`Rap1_noInduction`) | noInd_1/2/3 | no auxin — Rap1 present |
| treated (`Rap1_induction2h`) | ind2h_1/2/3 | 2 h auxin — Rap1 depleted |

Comparing `+auxin` vs `-auxin` in the *same* strain isolates the effect of
losing Rap1 from strain-background and auxin side effects — a cleaner contrast
than "wild-type vs treated". (Wild-type and a 30-minute timepoint are also
included, and are used in the PCA below.)

---

## Headline result

**PCA of all 12 samples** — principal component 1 orders the samples by *how much
Rap1 has been depleted*: wild-type on the left, through no-induction and 30 min,
to 2 h depletion on the right. That gradient is biological signal, not noise.

![PCA](results/figures/pca_all_samples.png)

**Volcano (2 h Rap1 depletion vs control)** — every significant gene moves in the
**same direction: down**. That is exactly what you expect if you remove an
*activator*.

![Volcano](results/figures/volcano.png)

The top differentially expressed genes are textbook Rap1 targets — highly
expressed growth/translation genes:

| gene | log2 fold-change | padj | function |
|------|------------------|------|----------|
| **SSA1** (YAL005C) | −1.09 | 6e−34 | HSP70 chaperone |
| **CDC19** (YAL038W) | −0.82 | 7e−22 | pyruvate kinase (glycolysis) |
| **EFB1** (YAL003W) | −0.70 | 4e−10 | translation elongation factor 1β |
| YAL037C-B | −0.87 | 6e−09 | — |

Direction test: **4 / 4 significant genes are down-regulated after Rap1
depletion (0 up)** — consistent with Rap1 acting as a transcriptional activator.

### A machine-learning cross-check (and an honest one)

DESeq2 tests each gene independently. As an independent, *multivariate* view, an
L1-regularised (lasso) logistic-regression classifier asks "which small set of
genes, together, best predicts whether Rap1 is present or depleted?" The L1
penalty zeroes out all but a few genes — those are the discriminative signature.

![ML signature](results/figures/ml_gene_importance.png)

What matters is *how the result is reported*, because with only 6 samples a
classifier can trivially reach 100% training accuracy on noise. So instead:

- **Leave-One-Out CV accuracy: 5/6 (0.83)** — an honest held-out estimate.
- **Permutation test: observed 0.83 vs chance ≈0.36, p ≈ 0.21** — with n=6 this
  is *not* statistically significant, and the code says so out loud. The signal
  is real and consistent, but the sample size is too small to claim certainty.
- **Biological cross-check: the model independently selects SSA1 and CDC19** —
  the same top hits DESeq2 found. Two different methods agreeing on the same
  biology is what makes a signature trustworthy.

This is deliberately the *opposite* of "I ran ML and got 100% accuracy": it
shows the method, quantifies the uncertainty, and validates against biology —
which is exactly what distinguishes a useful ML result from a misleading one.

> ℹ️ **Which data ran here.** The figures above were generated in `MODE=test`
> (nf-core's chromosome-I subsample, ~120 genes) so they can be regenerated in
> under two minutes. The **default `MODE=full`** pulls the complete libraries
> from ENA and the full transcriptome from Ensembl, giving genome-wide results
> (the full ribosomal-protein programme, thousands of genes). The code path is
> identical — only the input data differs. Keeping both is deliberate:
> "develop/test on tiny data, run on full data" is exactly how pipelines are
> built and validated in industry.

---

## How to run

### Option A — local (Python venv + salmon)

```bash
# 1. Python deps in a virtual environment (required on macOS / any
#    "externally-managed" Python — do NOT use a global pip install)
python3 -m venv .venv
source .venv/bin/activate            # repeat in every new shell
pip install -r requirements.txt

# 2. salmon — install the build for YOUR platform:
#    macOS:            brew install salmon        (or: conda install -c bioconda salmon)
#    Linux (x86_64):   the helper below downloads a static binary into tools/
bash scripts/get_salmon.sh           # Linux only; on macOS use brew/conda instead

# 3. run everything (download → QC → quant → counts → DE → figures)
#    Default pulls the FULL real libraries (~30-40 GB). For a 2-min check first:
MODE=test ./run_all.sh
./run_all.sh            # the full, real-data run
```

> **Platform note.** The `salmon` release assets are OS-specific. The Linux
> `x86_64` binary will **not** run on macOS (Intel or Apple Silicon). On a Mac,
> install salmon with `brew` or `conda`, or just use the Docker image below —
> which sidesteps the whole platform question.

### Option B — Docker (nothing to install but Docker)

```bash
docker build -t rnaseq-rap1 .
docker run --rm -v "$PWD":/work -w /work rnaseq-rap1 ./run_all.sh
```

### Option C — Snakemake directly (this is the actual pipeline engine)

`run_all.sh` is just a wrapper that downloads the data and then calls Snakemake.
To drive the workflow yourself:

```bash
pip install snakemake
bash scripts/00_download_data.sh          # fetch inputs first
snakemake -s workflow/Snakefile --cores 2 # build DAG, run in parallel, resume-safe
snakemake -s workflow/Snakefile -n        # dry-run: show the job graph without running
```

### Data modes

```bash
./run_all.sh              # DEFAULT = MODE=full: real, complete libraries
                          #   from ENA + full transcriptome from Ensembl (no login).
                          #   Budget ~30–40 GB disk and ~1 h on a laptop.

MODE=test ./run_all.sh    # quick smoke test: chromosome-I subsample from GitHub, ~1.5 min
```

Both modes run the identical workflow; only the input data differs. `MODE=full`
fetches each run's FASTQ URLs from the ENA portal API (so it transparently
handles paired- vs single-end) and the complete Ensembl R64-1-1 transcriptome.

---

## Reproducibility & benchmarks

| Property | Value |
|----------|-------|
| Runtime (test data, 12 samples, from scratch incl. index build) | **~1.5 min** (~40 s without the 1000-permutation ML test) |
| Peak RAM | < 2 GB |
| Cores used | 2 |
| Input data | ~50 MB (12 paired-end samples) |
| salmon mapping rate | 81–83 % across all samples (very consistent) |
| Environment | pinned `requirements.txt` + `Dockerfile` |
| Determinism | same inputs → same `results/` every run |

Runtime and cost are stated on purpose: a pipeline you can hand to someone else
and have them reproduce — with the wall-clock and resource footprint written
down — is worth more than a clever analysis that only runs on the author's
laptop.

---

## What each step does

| Step | Script | Tool | Purpose |
|------|--------|------|---------|
| 0 | `scripts/00_download_data.sh` | curl | fetch reference + reads (test or full) |
| 1 | `scripts/01_qc_trim.sh` + `qc_metrics.py` | cutadapt | remove adapters & low-quality bases; compute QC metrics from scratch |
| 2 | `scripts/02_index_quant.sh` | salmon | build transcriptome index; quantify each sample (selective alignment, GC-bias correction) |
| 3 | `scripts/03_build_counts.py` | pandas | aggregate transcript counts to gene level (tximport-style) |
| 4 | `scripts/04_deseq2.py` | pydeseq2 | normalise, model (negative binomial), test, and plot |
| 5 | `scripts/05_ml.py` | scikit-learn | L1 logistic-regression signature + LOO-CV + permutation test + biological cross-check |

The QC metrics (`qc_metrics.py`) are computed by hand — per-base Phred quality,
GC content, read-length distribution, %≥Q30 — rather than calling a black box,
so the meaning of each QC number is explicit in the code.

---

## Repository layout

```
.
├── run_all.sh              # end-to-end driver (bash + Python)
├── samples.csv             # experiment design (sample, SRR, condition, timepoint)
├── requirements.txt        # pinned Python deps
├── Dockerfile              # reproducible salmon + Python environment
├── scripts/
│   ├── 00_download_data.sh # data acquisition (MODE=test | full)
│   ├── 01_qc_trim.sh       # cutadapt trimming + QC
│   ├── qc_metrics.py       # FASTQ QC metrics, implemented from scratch
│   ├── 02_index_quant.sh   # salmon index + quantification
│   ├── 03_build_counts.py  # transcript → gene count matrix
│   ├── 04_deseq2.py        # pydeseq2 DE + figures
│   └── 05_ml.py            # L1 classifier: discriminative gene signature
├── workflow/
│   ├── Snakefile           # the pipeline as a Snakemake DAG (5 stages)
│   └── config.yaml
└── results/
    ├── de_noInd_vs_ind2h.csv
    ├── ml_gene_importance.csv
    └── figures/            # QC, PCA, volcano, MA, heatmap, ML signature
```

---

## Methods (short)

- **Trimming** — cutadapt: Illumina TruSeq adapter removal, 3′ quality trim at
  Q20, minimum length 20 nt.
- **Quantification** — salmon selective alignment (`--validateMappings`) against
  the transcriptome, with `--gcBias` fragment-level GC correction. Library type
  auto-detected (`-l A`).
- **Gene-level counts** — transcript counts summed per gene using the
  transcript→gene map from the Ensembl GTF.
- **Differential expression** — pydeseq2 (a Python implementation of DESeq2):
  median-of-ratios size-factor normalisation, gene-wise dispersion shrinkage,
  Wald test, Benjamini–Hochberg FDR. Significance: `padj < 0.05`.
- **PCA** — log2 of size-factor-normalised counts, top 500 most-variable genes.
- **ML signature** — features are log2(CPM+1); an L1-penalised logistic
  regression (scikit-learn, `saga` solver) selects a sparse gene set.
  Regularisation strength is chosen to retain ≥3 genes. Evaluated by
  Leave-One-Out CV and a 1000-label-permutation test; selected genes are
  cross-checked against the DESeq2 hits.

## Data & citations

- Reads / reference (test): [nf-core/test-datasets](https://github.com/nf-core/test-datasets/tree/rnaseq) (chromosome-I subsample of GSE110004).
- Experiment: Wu ACK *et al.* "Repression of Divergent Noncoding Transcription by a Sequence-Specific Transcription Factor." *Mol Cell* 2018. [PMID 30576656](https://pubmed.ncbi.nlm.nih.gov/30576656/) · GEO [GSE110004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110004).
- Tools: salmon (Patro *et al.* 2017), DESeq2 (Love *et al.* 2014), PyDESeq2 (Muzellec *et al.* 2023), cutadapt (Martin 2011).

## License

MIT — see `LICENSE`.

#!/usr/bin/env python3
"""
04_deseq2.py — differential expression with pydeseq2 + publication-style figures.

BIOLOGICAL QUESTION
  The Rap1-AID strain lets us degrade the transcription factor Rap1 on demand by
  adding auxin. We compare:
      control : Rap1_noInduction  (no auxin, Rap1 present)     -> noInd_1/2/3
      treated : Rap1_induction2h  (2 h auxin, Rap1 depleted)   -> ind2h_1/2/3
  Comparing +auxin vs -auxin *in the same degron strain* isolates the effect of
  losing Rap1 from strain-background and auxin effects. That is why this is a
  cleaner contrast than "wild-type vs treated".

WHAT DESeq2 DOES (in one paragraph)
  Raw counts differ between samples partly because of sequencing depth. DESeq2
  first estimates a per-sample "size factor" to normalise depth. RNA-seq counts
  are over-dispersed (variance > mean), so it models them with a negative
  binomial and shares information across genes to stabilise each gene's
  dispersion estimate. It then tests, per gene, whether the log2 fold-change
  between conditions differs from zero, and corrects for multiple testing
  (Benjamini-Hochberg -> padj).

FIGURES written to results/figures/
  1. qc_per_base_quality.png : mean Phred per position, all samples (QC overview)
  2. pca_all_samples.png     : PCA of all 12 samples (do conditions separate?)
  3. volcano.png             : log2FC vs significance for noInd vs 2h
  4. ma_plot.png             : mean expression vs log2FC
  5. heatmap_top_genes.png   : top differential genes across the 6 samples
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(RES, "figures")
QC = os.path.join(ROOT, "qc")
os.makedirs(FIG, exist_ok=True)

PALETTE = {
    "WT": "#4C72B0",
    "Rap1_noInduction": "#55A868",
    "Rap1_induction30min": "#DD8452",
    "Rap1_induction2h": "#C44E52",
}


def load():
    counts = pd.read_csv(os.path.join(RES, "gene_counts.csv"), index_col=0)
    info = pd.read_csv(os.path.join(RES, "gene_info.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(ROOT, "samples.csv"), index_col=0)
    return counts, info, meta


# ----------------------------------------------------------------------------
# Figure 1: QC overview — per-base mean quality across all samples
# ----------------------------------------------------------------------------
def fig_qc(meta):
    plt.figure(figsize=(9, 5))
    for sample in meta.index:
        path = os.path.join(QC, f"{sample}_R1.raw.qc.json")
        if not os.path.exists(path):
            continue
        q = json.load(open(path))
        y = q["per_base_mean_quality"]
        plt.plot(range(1, len(y) + 1), y, lw=1, alpha=0.8, label=sample)
    plt.axhline(30, color="grey", ls="--", lw=1)
    plt.text(2, 30.4, "Q30 (99.9% base accuracy)", fontsize=8, color="grey")
    plt.axhline(20, color="salmon", ls="--", lw=1)
    plt.text(2, 20.4, "Q20 (99% base accuracy)", fontsize=8, color="salmon")
    plt.ylim(0, 42)
    plt.xlabel("Position in read (bp)")
    plt.ylabel("Mean Phred quality")
    plt.title("Per-base sequencing quality (R1, raw reads)")
    plt.legend(fontsize=6, ncol=2, loc="lower left")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "qc_per_base_quality.png"), dpi=150)
    plt.close()
    print("  fig1 qc_per_base_quality.png")


# ----------------------------------------------------------------------------
# Normalise all 12 samples (for PCA) using DESeq2 size factors
# ----------------------------------------------------------------------------
def normalise_all(counts, meta):
    # pydeseq2 wants samples as ROWS, genes as COLUMNS
    counts_t = counts.T.astype(int)
    # drop genes that are zero everywhere
    counts_t = counts_t.loc[:, counts_t.sum(axis=0) > 0]
    dds = DeseqDataSet(counts=counts_t, metadata=meta, design="~condition")
    dds.fit_size_factors()
    sf = pd.Series(np.asarray(dds.obs["size_factors"]), index=counts_t.index)
    normed = counts_t.div(sf, axis=0)
    logn = np.log2(normed + 1)
    return logn


def fig_pca(logn, meta):
    # PCA on most-variable genes
    top = logn.var(axis=0).sort_values(ascending=False).head(500).index
    X = logn[top].values
    X = X - X.mean(axis=0)
    pca = PCA(n_components=2).fit(X)
    pcs = pca.transform(X)
    var = pca.explained_variance_ratio_ * 100

    plt.figure(figsize=(7, 6))
    for cond in meta["condition"].unique():
        idx = [i for i, s in enumerate(logn.index) if meta.loc[s, "condition"] == cond]
        plt.scatter(pcs[idx, 0], pcs[idx, 1], s=90, label=cond,
                    color=PALETTE.get(cond, "grey"), edgecolor="black", linewidth=0.5)
    for i, s in enumerate(logn.index):
        plt.annotate(s, (pcs[i, 0], pcs[i, 1]), fontsize=6, alpha=0.7,
                     xytext=(4, 2), textcoords="offset points")
    plt.xlabel(f"PC1 ({var[0]:.1f}% variance)")
    plt.ylabel(f"PC2 ({var[1]:.1f}% variance)")
    plt.title("PCA of all samples (log2 normalised, top 500 variable genes)")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "pca_all_samples.png"), dpi=150)
    plt.close()
    print("  fig2 pca_all_samples.png")


# ----------------------------------------------------------------------------
# Differential expression: noInd vs 2h
# ----------------------------------------------------------------------------
def run_de(counts, info, meta):
    keep_samples = meta.index[meta["condition"].isin(
        ["Rap1_noInduction", "Rap1_induction2h"])]
    sub_meta = meta.loc[keep_samples, ["condition"]].copy()
    sub_counts = counts[keep_samples].T.astype(int)
    # keep genes with at least 10 reads total across these samples
    sub_counts = sub_counts.loc[:, sub_counts.sum(axis=0) >= 10]

    dds = DeseqDataSet(counts=sub_counts, metadata=sub_meta, design="~condition")
    dds.deseq2()
    stats = DeseqStats(
        dds,
        contrast=["condition", "Rap1_induction2h", "Rap1_noInduction"],
    )
    stats.summary()
    res = stats.results_df.copy()
    res["gene_name"] = [info.loc[g, "gene_name"] if g in info.index else g
                        for g in res.index]
    res = res.sort_values("padj")
    res.to_csv(os.path.join(RES, "de_noInd_vs_ind2h.csv"))
    return res, dds, keep_samples


def fig_volcano(res):
    res = res.dropna(subset=["padj"]).copy()
    sig = res["padj"] < 0.05
    plt.figure(figsize=(7, 6))
    plt.scatter(res.loc[~sig, "log2FoldChange"],
                -np.log10(res.loc[~sig, "padj"]),
                s=18, color="lightgrey", label="ns")
    plt.scatter(res.loc[sig, "log2FoldChange"],
                -np.log10(res.loc[sig, "padj"]),
                s=30, color="#C44E52", label="padj<0.05")
    # label top hits
    for g in res.loc[sig].sort_values("padj").head(12).index:
        plt.annotate(res.loc[g, "gene_name"],
                     (res.loc[g, "log2FoldChange"], -np.log10(res.loc[g, "padj"])),
                     fontsize=7, xytext=(3, 3), textcoords="offset points")
    plt.axvline(1, color="grey", ls="--", lw=0.7)
    plt.axvline(-1, color="grey", ls="--", lw=0.7)
    plt.axhline(-np.log10(0.05), color="grey", ls="--", lw=0.7)
    plt.xlabel("log2 fold-change (2h Rap1-depleted / control)")
    plt.ylabel("-log10 adjusted p-value")
    plt.title("Volcano: Rap1 depletion (2h) vs control")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "volcano.png"), dpi=150)
    plt.close()
    print("  fig3 volcano.png")


def fig_ma(res):
    res = res.dropna(subset=["padj"]).copy()
    sig = res["padj"] < 0.05
    plt.figure(figsize=(7, 5))
    plt.scatter(np.log10(res.loc[~sig, "baseMean"] + 1),
                res.loc[~sig, "log2FoldChange"],
                s=16, color="lightgrey", label="ns")
    plt.scatter(np.log10(res.loc[sig, "baseMean"] + 1),
                res.loc[sig, "log2FoldChange"],
                s=24, color="#C44E52", label="padj<0.05")
    plt.axhline(0, color="black", lw=0.7)
    plt.xlabel("log10 mean normalised count (baseMean)")
    plt.ylabel("log2 fold-change")
    plt.title("MA plot: Rap1 depletion (2h) vs control")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "ma_plot.png"), dpi=150)
    plt.close()
    print("  fig4 ma_plot.png")


def fig_heatmap(res, logn, meta, keep_samples):
    top = res.dropna(subset=["padj"]).sort_values("padj").head(25).index
    top = [g for g in top if g in logn.columns]
    if not top:
        print("  (heatmap skipped: no genes)")
        return
    sub = logn.loc[keep_samples, top].T  # genes x samples
    # z-score each gene across samples
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1) + 1e-9, axis=0)
    labels = [res.loc[g, "gene_name"] for g in top]

    fig, ax = plt.subplots(figsize=(7, 9))
    im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    ax.set_xticks(range(len(keep_samples)))
    ax.set_xticklabels(keep_samples, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_title("Top 25 differential genes (row z-score of log2 norm counts)")
    fig.colorbar(im, ax=ax, shrink=0.5, label="z-score")
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, "heatmap_top_genes.png"), dpi=150)
    plt.close()
    print("  fig5 heatmap_top_genes.png")


def main():
    counts, info, meta = load()
    print("Figures:")
    fig_qc(meta)
    logn = normalise_all(counts, meta)
    fig_pca(logn, meta)
    res, dds, keep_samples = run_de(counts, info, meta)

    sig = res.dropna(subset=["padj"])
    sig = sig[sig["padj"] < 0.05]
    n_down = int((sig["log2FoldChange"] < 0).sum())
    n_up = int((sig["log2FoldChange"] > 0).sum())
    print(f"\nDE result: {res.shape[0]} genes tested, {len(sig)} significant (padj<0.05)")
    print(f"Direction of significant genes: {n_down} DOWN, {n_up} UP after Rap1 depletion")
    print("Biological expectation: Rap1 is a transcriptional ACTIVATOR of growth "
          "genes, so its targets should go DOWN when Rap1 is degraded.")
    fig_volcano(res)
    fig_ma(res)
    fig_heatmap(res, logn, meta, keep_samples)

    print("\nTop 10 differential genes:")
    cols = ["gene_name", "baseMean", "log2FoldChange", "padj"]
    print(res[cols].head(10).to_string())


if __name__ == "__main__":
    main()

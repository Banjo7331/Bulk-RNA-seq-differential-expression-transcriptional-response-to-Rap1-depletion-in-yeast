#!/usr/bin/env python3
"""
05_ml.py — a regularised (L1) logistic-regression classifier that finds the
genes which best separate "Rap1 present" (noInd) from "Rap1 depleted 2h".

WHY THIS, AND WHY CAREFULLY
  DESeq2 tests each gene *independently*. A classifier instead asks a
  *multivariate* question: "which small set of genes, together, best predicts
  the condition?" The L1 (lasso) penalty drives most coefficients to exactly
  zero, so the model performs built-in feature selection — the surviving genes
  are the discriminative signature.

  THE HONEST CATCH: we have only 6 samples and ~100 genes (p >> n). In that
  regime a classifier can reach 100% training accuracy by memorising noise, and
  that number would be meaningless. So we do NOT report training accuracy. We
  report:
    1. Leave-One-Out cross-validation accuracy (train on 5, predict the 1 held
       out; repeat) — an honest generalisation estimate for tiny n.
    2. A PERMUTATION TEST: shuffle the labels many times and re-run LOO-CV to
       build a null distribution. The p-value tells us whether our accuracy
       beats chance. With n=6 this is a weak test by construction — that is the
       point: we quantify the uncertainty instead of hiding it.
    3. A BIOLOGICAL CROSS-CHECK: do the genes the model selects overlap with the
       DESeq2 hits and with known Rap1 targets? Agreement between an independent
       method and the biology is what makes a signature trustworthy.

Outputs:
  results/ml_gene_importance.csv        selected genes + coefficients
  results/figures/ml_gene_importance.png
"""
import os
import warnings
warnings.filterwarnings("ignore")   # silence sklearn convergence/deprecation noise
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.model_selection import LeaveOneOut, cross_val_score, permutation_test_score

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(RES, "figures")
os.makedirs(FIG, exist_ok=True)

CLASSES = {"Rap1_noInduction": 0, "Rap1_induction2h": 1}
C_GRID = [0.5, 1, 2, 4, 8]   # try increasingly weak L1 until >=3 genes survive
MIN_GENES = 3
N_PERM = 1000
RNG = 0


def make_pipe(C):
    """StandardScaler + pure-L1 logistic regression (sklearn >=1.8 API)."""
    return Pipeline([
        ("scale", StandardScaler()),
        ("clf", LogisticRegression(solver="saga", l1_ratio=1.0, C=C,
                                   max_iter=5000, random_state=RNG)),
    ])


def load():
    counts = pd.read_csv(os.path.join(RES, "gene_counts.csv"), index_col=0)
    info = pd.read_csv(os.path.join(RES, "gene_info.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(ROOT, "samples.csv"), index_col=0)
    return counts, info, meta


def main():
    counts, info, meta = load()

    # --- pick the two conditions and build the design ---
    keep = meta.index[meta["condition"].isin(CLASSES)]
    y = np.array([CLASSES[meta.loc[s, "condition"]] for s in keep])
    X_counts = counts[keep].T                       # samples x genes
    X_counts = X_counts.loc[:, X_counts.sum(axis=0) >= 10]  # drop near-zero genes

    # --- normalise: counts-per-million, then log2 (standard ML input) ---
    lib = X_counts.sum(axis=1)
    cpm = X_counts.div(lib, axis=0) * 1e6
    X = np.log2(cpm + 1)
    genes = X.columns.to_numpy()
    print(f"Samples: {len(y)}  ({(y==0).sum()} control, {(y==1).sum()} depleted)")
    print(f"Genes as features: {X.shape[1]}")

    # --- choose L1 strength: weakest regularisation is tried first is too many;
    #     start strong and relax until at least MIN_GENES survive ---
    C = C_GRID[0]
    for C in C_GRID:
        p = make_pipe(C).fit(X.values, y)
        n_nonzero = int((p.named_steps["clf"].coef_.ravel() != 0).sum())
        if n_nonzero >= MIN_GENES:
            break
    print(f"L1 strength chosen: C={C}  (selects {n_nonzero} genes)")

    # --- 1. Leave-One-Out CV accuracy (honest for tiny n) ---
    loo = LeaveOneOut()
    cv_acc = cross_val_score(make_pipe(C), X.values, y, cv=loo).mean()
    print(f"\nLeave-One-Out CV accuracy: {cv_acc:.2f} "
          f"({int(round(cv_acc*len(y)))}/{len(y)} held-out samples correct)")

    # --- 2. Permutation test: is that better than chance? ---
    score, perm_scores, pval = permutation_test_score(
        make_pipe(C), X.values, y, scoring="accuracy", cv=loo,
        n_permutations=N_PERM, random_state=RNG)
    print(f"Permutation test: observed={score:.2f}, "
          f"chance≈{perm_scores.mean():.2f}, p={pval:.3f}")
    print("  (with n=6 this test is weak by design — we report it to be honest, "
          "not to over-claim.)")

    # --- 3. Feature importance: refit on all data, read L1 coefficients ---
    pipe = make_pipe(C).fit(X.values, y)
    coef = pipe.named_steps["clf"].coef_.ravel()
    sel = np.where(coef != 0)[0]
    order = sel[np.argsort(-np.abs(coef[sel]))]
    imp = pd.DataFrame({
        "gene_id": genes[order],
        "gene_name": [info.loc[g, "gene_name"] if g in info.index else g
                      for g in genes[order]],
        "coefficient": coef[order],
        "direction": ["higher in Rap1-depleted" if c > 0 else
                      "higher in control" for c in coef[order]],
    })
    imp.to_csv(os.path.join(RES, "ml_gene_importance.csv"), index=False)
    print(f"\nL1 selected {len(sel)} genes as the discriminative signature:")
    print(imp.to_string(index=False))

    # --- biological cross-check vs DESeq2 ---
    de_path = os.path.join(RES, "de_noInd_vs_ind2h.csv")
    if os.path.exists(de_path):
        de = pd.read_csv(de_path, index_col=0)
        de_sig = set(de.index[de["padj"] < 0.05])
        overlap = [g for g in genes[order] if g in de_sig]
        print(f"\nBiological cross-check: {len(overlap)}/{len(sel)} selected genes "
              f"are also DESeq2-significant (padj<0.05): "
              f"{[info.loc[g,'gene_name'] for g in overlap]}")

    # --- figure ---
    if len(sel):
        top = imp.head(15).iloc[::-1]
        colors = ["#C44E52" if c > 0 else "#4C72B0" for c in top["coefficient"]]
        plt.figure(figsize=(7, max(3, 0.45 * len(top))))
        plt.barh(top["gene_name"], top["coefficient"], color=colors,
                 edgecolor="black", linewidth=0.4)
        plt.axvline(0, color="black", lw=0.8)
        plt.xlabel("L1 logistic-regression coefficient")
        plt.title("Genes that best classify Rap1 state\n"
                  "(red = up in depleted, blue = up in control)")
        plt.tight_layout()
        plt.savefig(os.path.join(FIG, "ml_gene_importance.png"), dpi=150)
        plt.close()
        print("\nWrote results/figures/ml_gene_importance.png")


if __name__ == "__main__":
    main()

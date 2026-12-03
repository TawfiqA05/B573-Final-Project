#!/usr/bin/env python3
"""13. Figures drawn in Python (matplotlib): PCA, batch check, volcano plots,
cross-platform scatter, ROC curves.

Every figure is saved as a 300 dpi PNG and a vector PDF in results/figures/.
Colors are from the Okabe-Ito palette, which stays readable with the common forms
of color blindness, and tumor/normal also differ in marker shape so the plots
work in black and white. Numbers shown on a figure are read from the tables and
from results/numbers/, never typed in.

Usage: python scripts/13_figures_python.py [pca] [batch] [volcano] [scatter] [roc]
       (no arguments = all figures)
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
NUMBERS = ROOT / "results" / "numbers"
FIGS = ROOT / "results" / "figures"

TUMOR, NORMAL = "#D55E00", "#0072B2"          # vermillion, blue
UP, DOWN, OTHER = "#D55E00", "#0072B2", "#B8B8B8"
ACCENT = "#009E73"                             # bluish green
plt.rcParams.update({
    "font.size": 15, "axes.titlesize": 17, "axes.labelsize": 16, "xtick.labelsize": 14,
    "ytick.labelsize": 14, "legend.fontsize": 13, "axes.spines.top": False, "axes.spines.right": False,
    "font.family": "DejaVu Sans", "pdf.fonttype": 42,
})


def num(step):
    return json.loads((NUMBERS / f"{step}.json").read_text())


def save(fig, name):
    FIGS.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGS / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGS / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def fig_pca():
    qc = num("05_qc")
    panels = [("qc_tcga_pca_scores.tsv", "TCGA-BRCA (RNA-seq)", "tcga"),
              ("qc_gse15852_pca_scores.tsv", "GSE15852 (microarray)", "gse")]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6))
    for ax, (file, title, key) in zip(axes, panels):
        d = pd.read_csv(TABLES / file, sep="\t")
        t, n = d[d.condition == "tumor"], d[d.condition == "normal"]
        small = len(d) > 300
        ax.scatter(t.PC1, t.PC2, s=14 if small else 60, c=TUMOR, marker="o", alpha=0.55 if small else 0.85,
                   linewidths=0, label=f"Tumor (n = {len(t)})")
        ax.scatter(n.PC1, n.PC2, s=34 if small else 70, c=NORMAL, marker="^", alpha=0.9, edgecolors="white",
                   linewidths=0.4, label=f"Normal (n = {len(n)})")
        ax.set_xlabel(f"PC1 ({qc[f'qc.{key}_pc1_variance_pct']}% of variance)")
        ax.set_ylabel(f"PC2 ({qc[f'qc.{key}_pc2_variance_pct']}% of variance)")
        ax.set_title(title)
        ax.legend(frameon=False, loc="best", markerscale=1.6 if small else 1)
    fig.suptitle("Principal component analysis, 500 most variable genes", y=1.0, fontsize=18)
    fig.tight_layout()
    save(fig, "fig1_pca")

    # TCGA again on PC2 and PC3, the two axes that separate tumor from normal best
    d = pd.read_csv(TABLES / "qc_tcga_pca_scores.tsv", sep="\t")
    auc = pd.read_csv(TABLES / "qc_pc_condition_auc.tsv", sep="\t")
    auc = auc[auc.dataset == "TCGA-BRCA"].set_index("pc").auc_tumor_vs_normal
    fig, ax = plt.subplots(figsize=(7.5, 6))
    t, n = d[d.condition == "tumor"], d[d.condition == "normal"]
    ax.scatter(t.PC2, t.PC3, s=14, c=TUMOR, alpha=0.55, linewidths=0, label=f"Tumor (n = {len(t)})")
    ax.scatter(n.PC2, n.PC3, s=34, c=NORMAL, marker="^", alpha=0.9, edgecolors="white", linewidths=0.4,
               label=f"Normal (n = {len(n)})")
    ax.set_xlabel(f"PC2 (separates tumor/normal with AUC {auc['PC2']:.2f})")
    ax.set_ylabel(f"PC3 (AUC {auc['PC3']:.2f})")
    ax.set_title("TCGA-BRCA, PC2 against PC3")
    ax.legend(frameon=False, markerscale=1.6)
    fig.tight_layout()
    save(fig, "figS1_tcga_pca_pc2_pc3")


def fig_batch():
    r2 = pd.read_csv(TABLES / "qc_tcga_batch_r2.tsv", sep="\t")
    qc = num("05_qc")
    fig, ax = plt.subplots(figsize=(9, 5.5))
    x = np.arange(len(r2)); w = 0.27
    ax.bar(x - w, r2.adj_r2_condition, w, color=TUMOR, label="Tumor vs normal")
    ax.bar(x, r2.adj_r2_tss_after_condition.clip(lower=0), w, color=NORMAL, hatch="//", edgecolor="white",
           label="Tissue source site (after tumor/normal)")
    ax.bar(x + w, r2.adj_r2_plate_after_condition.clip(lower=0), w, color=ACCENT, hatch="..", edgecolor="white",
           label="Plate (after tumor/normal)")
    ax.axhline(qc["qc.batch_r2_threshold"], color="black", ls="--", lw=1.2)
    ax.text(-0.45, qc["qc.batch_r2_threshold"] + 0.008, 'Our threshold for a "large" batch effect',
            ha="left", va="bottom", fontsize=13)
    ax.set_xticks(x); ax.set_xticklabels([f"{p}\n({v * 100:.0f}%)" for p, v in zip(r2.pc, r2.variance_explained)])
    ax.set_ylabel("Adjusted R squared"); ax.set_ylim(0, max(0.36, r2.adj_r2_condition.max() * 1.15))
    ax.set_title("TCGA-BRCA: what each principal component tracks")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)
    fig.tight_layout()
    save(fig, "figS2_tcga_batch_check")


def label_points(ax, xs, ys, names):
    """Labels in a tidy column at the outer edge of the plot, joined to their points by thin lines."""
    xs, ys = np.asarray(xs), np.asarray(ys)
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    for side in (-1, 1):
        idx = [i for i in np.argsort(-ys) if (xs[i] > 0) == (side > 0)]
        slots = np.linspace(y1 - 0.04 * (y1 - y0), y1 - 0.42 * (y1 - y0), max(len(idx), 2))
        for slot, i in zip(slots, idx):
            xt = x1 - 0.02 * (x1 - x0) if side > 0 else x0 + 0.02 * (x1 - x0)
            ax.annotate(names[i], (xs[i], ys[i]), xytext=(xt, slot), fontsize=12,
                        ha="right" if side > 0 else "left", va="center",
                        arrowprops=dict(arrowstyle="-", color="0.35", lw=0.7, shrinkA=1, shrinkB=2))


def fig_volcano():
    de = num("06_de_tcga"); g7 = num("07_de_gse15852")
    t = pd.read_csv(TABLES / "tcga_de_results.tsv.gz", sep="\t")
    g = pd.read_csv(TABLES / "gse15852_de_results.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.8))

    # TCGA: the fold change and the adjusted p-value of the test we used, which asks
    # whether the change is larger than 2-fold (see deviations.md, D5, for why the
    # fold change shown is the unshrunken one).
    ax = axes[0]
    p = t.padj_threshold_unpaired.fillna(1.0).to_numpy()
    floor = p[p > 0].min()
    y = -np.log10(np.maximum(p, floor))          # p-values that underflow to 0 are drawn at the smallest value seen
    x = t.lfc_unpaired.to_numpy()
    deg = t.is_deg.to_numpy(); up = deg & (t.direction == "up").to_numpy(); dn = deg & (t.direction == "down").to_numpy()
    ax.scatter(x[~deg], y[~deg], s=5, c=OTHER, linewidths=0, rasterized=True, label="Not a DEG")
    ax.scatter(x[up], y[up], s=7, c=UP, linewidths=0, rasterized=True, label=f"Higher in tumor ({de['de.tcga_degs_up']:,})")
    ax.scatter(x[dn], y[dn], s=7, c=DOWN, marker="s", linewidths=0, rasterized=True,
               label=f"Lower in tumor ({de['de.tcga_degs_down']:,})")
    for v in (-1, 1):
        ax.axvline(v, color="black", ls=":", lw=1)
    ax.set_xlabel("log2 fold change, tumor vs normal")
    ax.set_ylabel("-log10 adjusted p (test of more than 2-fold)")
    ax.set_title(f"TCGA-BRCA: {de['de.tcga_degs']:,} DEGs of {de['de.tcga_genes_tested']:,} genes")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, markerscale=2.5,
              handletextpad=0.2, columnspacing=1.0)

    # GSE15852: limma, paired
    ax = axes[1]
    yg = -np.log10(g.padj.to_numpy()); xg = g.lfc.to_numpy()
    sig = g.significant.to_numpy(); gu = sig & (xg > 0); gd = sig & (xg < 0)
    ax.scatter(xg[~sig], yg[~sig], s=6, c=OTHER, linewidths=0, rasterized=True, label="Not significant")
    ax.scatter(xg[gu], yg[gu], s=9, c=UP, linewidths=0, rasterized=True, label=f"Higher in tumor ({g7['de.gse_significant_up']:,})")
    ax.scatter(xg[gd], yg[gd], s=9, c=DOWN, marker="s", linewidths=0, rasterized=True,
               label=f"Lower in tumor ({g7['de.gse_significant_down']:,})")
    ax.axhline(-np.log10(0.05), color="black", ls=":", lw=1)
    lim = np.abs(xg).max() * 1.55
    ax.set_xlim(-lim, lim); ax.set_ylim(-0.4, yg.max() * 1.06)
    top = g.reindex(g.t.abs().sort_values(ascending=False).index).head(8)
    label_points(ax, top.lfc.to_numpy(), -np.log10(top.padj.to_numpy()), top.symbol.tolist())
    ax.set_xlabel("log2 fold change, tumor vs normal (paired)")
    ax.set_ylabel("-log10 adjusted p")
    ax.set_title(f"GSE15852: {g7['de.gse_significant']:,} of {g7['de.gse_genes_tested']:,} genes at FDR 5%")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, markerscale=2,
              handletextpad=0.2, columnspacing=1.0)
    fig.tight_layout()
    save(fig, "fig2_volcano")


def fig_scatter():
    rep = num("08_replication")
    m = pd.read_csv(TABLES / "replication_shared_genes.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(8.2, 7))
    cons = m.consensus.to_numpy(); deg = m.tcga_deg.to_numpy()
    up = cons & (m.tcga_direction == "up").to_numpy(); dn = cons & (m.tcga_direction == "down").to_numpy()
    notrep = deg & ~cons; rest = ~deg
    ax.scatter(m.tcga_lfc[rest], m.gse_lfc[rest], s=5, c=OTHER, linewidths=0, rasterized=True,
               label=f"Not a TCGA DEG ({rest.sum():,})")
    ax.scatter(m.tcga_lfc[notrep], m.gse_lfc[notrep], s=14, facecolors="none", edgecolors="black", linewidths=0.7,
               rasterized=True, label=f"TCGA DEG, not replicated ({notrep.sum():,})")
    ax.scatter(m.tcga_lfc[up], m.gse_lfc[up], s=14, c=UP, linewidths=0, rasterized=True,
               label=f"Consensus, higher in tumor ({up.sum():,})")
    ax.scatter(m.tcga_lfc[dn], m.gse_lfc[dn], s=14, c=DOWN, marker="s", linewidths=0, rasterized=True,
               label=f"Consensus, lower in tumor ({dn.sum():,})")
    ax.axhline(0, color="black", lw=0.8); ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("TCGA-BRCA log2 fold change (RNA-seq)")
    ax.set_ylabel("GSE15852 log2 fold change (microarray)")
    ax.set_title(f"{rep['rep.shared_genes']:,} genes measured on both platforms\n"
                 f"Spearman rho = {rep['rep.spearman_rho']:.2f}")
    ax.legend(frameon=False, loc="lower right", fontsize=12, markerscale=1.8)
    fig.tight_layout()
    save(fig, "fig3_cross_platform_scatter")


def fig_roc():
    c = num("11_classifier")
    cv = pd.read_csv(TABLES / "classifier_cv_predictions.tsv", sep="\t")
    ext = pd.read_csv(TABLES / "classifier_external_predictions.tsv", sep="\t")
    styles = {"l1_logistic": ("L1 logistic regression", TUMOR, "-"), "random_forest": ("Random forest", NORMAL, "--")}
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.2))
    for ax, d, key, title in [(axes[0], cv, "cv_auc_pooled", "Inside TCGA-BRCA\n(5-fold cross-validation)"),
                              (axes[1], ext, "gse_auc", "Tested on GSE15852\n(microarray, never used in training)")]:
        for name, (label, color, ls) in styles.items():
            s = d[d.model == name]
            fpr, tpr, _ = roc_curve(s.tumor, s.prob_tumor)
            ax.plot(fpr, tpr, color=color, ls=ls, lw=2.8, label=f"{label} (AUC {c[f'clf.{name}.{key}']:.3f})")
        ax.plot([0, 1], [0, 1], color="0.6", lw=1, ls=":")
        ax.set_xlabel("False positive rate (1 - specificity)"); ax.set_ylabel("True positive rate (sensitivity)")
        ax.set_title(title); ax.set_aspect("equal"); ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    save(fig, "fig6_roc_curves")


FIGURES = {"pca": fig_pca, "batch": fig_batch, "volcano": fig_volcano, "scatter": fig_scatter, "roc": fig_roc}

if __name__ == "__main__":
    for name in (sys.argv[1:] or FIGURES):
        FIGURES[name]()

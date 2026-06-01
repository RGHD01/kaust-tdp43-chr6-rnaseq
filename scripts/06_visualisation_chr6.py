#!/usr/bin/env python3
"""
Script: 06_visualisation_chr6.py
Project: TDP-43 KO RNA-seq — Chromosome 6 Analysis
Step: Generate all publication-quality figures
Input:  counts/gene_counts.tsv
        results/tables/deseq2_results_chr6.csv
        results/tables/vst_counts_chr6.tsv
        counts/sample_info.tsv
Output: results/figures/  (7 PNG plots)
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from sklearn.decomposition import PCA

# ── Paths ─────────────────────────────────────────────────────────────────────
HOME        = os.path.expanduser("~")
PROJECT     = os.path.join(HOME, "genomics_chr6")
COUNTS      = os.path.join(PROJECT, "counts", "gene_counts.tsv")
TPM         = os.path.join(PROJECT, "counts", "gene_tpm.tsv")
DESEQ2      = os.path.join(PROJECT, "results", "tables", "deseq2_results_chr6.csv")
VST         = os.path.join(PROJECT, "results", "tables", "vst_counts_chr6.tsv")
SAMPLE_INFO = os.path.join(PROJECT, "counts", "sample_info.tsv")
OUT_DIR     = os.path.join(PROJECT, "results", "figures")
os.makedirs(OUT_DIR, exist_ok=True)

# ── Colour palette ────────────────────────────────────────────────────────────
COLORS = {"KO": "#E63946", "WT": "#2D6A4F"}
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "figure.dpi":  150,
    "axes.spines.top":   False,
    "axes.spines.right": False,
})

print("=" * 50)
print(" Step 6: Visualisation — chr6")
print("=" * 50)

# ── Load data ─────────────────────────────────────────────────────────────────
for f in [COUNTS, DESEQ2]:
    if not os.path.exists(f):
        sys.exit(f"ERROR: Required file not found: {f}\nRun steps 4 and 5 first.")

counts  = pd.read_csv(COUNTS, sep="\t", index_col=0)
meta    = pd.read_csv(SAMPLE_INFO, sep="\t")
de      = pd.read_csv(DESEQ2)
vst_df  = pd.read_csv(VST, sep="\t", index_col=0) if os.path.exists(VST) else None

samples  = meta["sample_id"].tolist()
cond_map = dict(zip(meta["sample_id"], meta["condition"]))
sample_colors = [COLORS[cond_map[s]] for s in samples]

print(f"Genes loaded:   {len(counts)}")
print(f"Samples:        {samples}")

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE 1 — Library sizes
# ─────────────────────────────────────────────────────────────────────────────
print("\n[1/7] Library sizes...")
lib_sizes = counts[samples].sum() / 1e6

fig, ax = plt.subplots(figsize=(9, 5))
bars = ax.bar(samples, lib_sizes, color=sample_colors, edgecolor="white", linewidth=0.5)
ax.set_ylabel("Total Counts (millions)", fontsize=12)
ax.set_title("Library Sizes", fontsize=14, fontweight="bold")
ax.tick_params(axis="x", rotation=30)
for bar, val in zip(bars, lib_sizes):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.02,
            f"{val:.2f}M", ha="center", va="bottom", fontsize=9)
legend = [mpatches.Patch(color=v, label=k) for k, v in COLORS.items()]
ax.legend(handles=legend, frameon=False)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "library_sizes.png"), dpi=150, bbox_inches="tight")
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE 2 — Count distribution (violin)
# ─────────────────────────────────────────────────────────────────────────────
print("[2/7] Count distribution...")
log_counts = np.log10(counts[samples] + 1)
fig, ax = plt.subplots(figsize=(10, 5))
parts = ax.violinplot([log_counts[s] for s in samples], positions=range(len(samples)),
                       showmedians=True, showextrema=False)
for i, (pc, s) in enumerate(zip(parts["bodies"], samples)):
    pc.set_facecolor(COLORS[cond_map[s]])
    pc.set_alpha(0.8)
parts["cmedians"].set_color("black")
ax.set_xticks(range(len(samples)))
ax.set_xticklabels(samples, rotation=30)
ax.set_ylabel("log10(counts + 1)", fontsize=12)
ax.set_title("Count Distribution per Sample", fontsize=14, fontweight="bold")
legend = [mpatches.Patch(color=v, label=k) for k, v in COLORS.items()]
ax.legend(handles=legend, frameon=False)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "count_boxplot_distribution.png"), dpi=150, bbox_inches="tight")
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE 3 — PCA (on VST or log2-TPM)
# ─────────────────────────────────────────────────────────────────────────────
print("[3/7] PCA plot...")
if vst_df is not None:
    mat = vst_df[samples].T
    label = "VST-normalised counts"
else:
    tpm = pd.read_csv(TPM, sep="\t", index_col=0) if os.path.exists(TPM) else counts
    mat = np.log2(tpm[samples].T + 1)
    label = "log2(TPM + 1)"

pca   = PCA(n_components=2)
pc    = pca.fit_transform(mat)
var   = pca.explained_variance_ratio_ * 100

fig, ax = plt.subplots(figsize=(7, 6))
for s, (x, y) in zip(samples, pc):
    ax.scatter(x, y, color=COLORS[cond_map[s]], s=130, zorder=3, edgecolors="white", linewidth=0.8)
    ax.annotate(s, (x, y), textcoords="offset points", xytext=(7, 3), fontsize=9)
ax.axhline(0, color="grey", lw=0.5, ls="--")
ax.axvline(0, color="grey", lw=0.5, ls="--")
ax.set_xlabel(f"PC1 ({var[0]:.1f}% variance)", fontsize=11)
ax.set_ylabel(f"PC2 ({var[1]:.1f}% variance)", fontsize=11)
ax.set_title("PCA of Gene Expression: KO vs WT\n(Chr6)", fontsize=13, fontweight="bold")
legend = [mpatches.Patch(color=v, label=k) for k, v in COLORS.items()]
ax.legend(handles=legend, title="Condition", frameon=True, framealpha=0.8)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "pca_ko_vs_wt.png"), dpi=150, bbox_inches="tight")
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE 4 — Volcano plot
# ─────────────────────────────────────────────────────────────────────────────
print("[4/7] Volcano plot...")
de_clean = de.dropna(subset=["padj", "log2FoldChange"])
UP   = (de_clean["padj"] < 0.05) & (de_clean["log2FoldChange"] >  1)
DOWN = (de_clean["padj"] < 0.05) & (de_clean["log2FoldChange"] < -1)
NS   = ~(UP | DOWN)

fig, ax = plt.subplots(figsize=(9, 7))
ax.scatter(de_clean.loc[NS, "log2FoldChange"],  -np.log10(de_clean.loc[NS,  "padj"]), c="#AAAAAA", s=12, alpha=0.5, label=f"Not Significant ({NS.sum()})")
ax.scatter(de_clean.loc[UP,   "log2FoldChange"], -np.log10(de_clean.loc[UP,  "padj"]), c="#E63946", s=25, alpha=0.85, label=f"Upregulated ({UP.sum()})")
ax.scatter(de_clean.loc[DOWN, "log2FoldChange"], -np.log10(de_clean.loc[DOWN,"padj"]), c="#457B9D", s=25, alpha=0.85, label=f"Downregulated ({DOWN.sum()})")
ax.axhline(-np.log10(0.05), color="black", lw=0.8, ls="--")
ax.axvline( 1, color="black", lw=0.8, ls="--")
ax.axvline(-1, color="black", lw=0.8, ls="--")
ax.set_xlabel("log2 Fold Change", fontsize=12)
ax.set_ylabel("-log10(p-value)", fontsize=12)
ax.set_title("Volcano Plot: KO vs WT (Chr6)", fontsize=14, fontweight="bold")
ax.legend(frameon=True, framealpha=0.9, fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "volcano_plot.png"), dpi=150, bbox_inches="tight")
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE 5 — MA plot
# ─────────────────────────────────────────────────────────────────────────────
print("[5/7] MA plot...")
de_ma  = de.dropna(subset=["baseMean", "log2FoldChange", "padj"])
sig_ma = de_ma["padj"] < 0.05

fig, ax = plt.subplots(figsize=(9, 6))
ax.scatter(np.log10(de_ma.loc[~sig_ma, "baseMean"] + 1), de_ma.loc[~sig_ma, "log2FoldChange"],
           c="#AAAAAA", s=10, alpha=0.4, label="NS")
ax.scatter(np.log10(de_ma.loc[sig_ma,  "baseMean"] + 1), de_ma.loc[sig_ma,  "log2FoldChange"],
           c="#E63946", s=20, alpha=0.8, label=f"Significant (padj<0.05, n={sig_ma.sum()})")
ax.axhline(0,  color="black", lw=1)
ax.axhline( 1, color="#457B9D", lw=0.8, ls="--", alpha=0.7)
ax.axhline(-1, color="#457B9D", lw=0.8, ls="--", alpha=0.7)
ax.set_xlabel("log10(Mean Expression + 1)", fontsize=12)
ax.set_ylabel("log2 Fold Change (KO/WT)", fontsize=12)
ax.set_title("MA Plot: KO vs WT (Chr6)", fontsize=14, fontweight="bold")
ax.legend(frameon=True, framealpha=0.9, fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "MA_plot.png"), dpi=150, bbox_inches="tight")
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE 6 — Sample correlation heatmap
# ─────────────────────────────────────────────────────────────────────────────
print("[6/7] Sample correlation heatmap...")
log_mat = np.log2(counts[samples] + 1)
corr    = log_mat.corr()

row_colors = pd.Series([COLORS[cond_map[s]] for s in samples], index=samples)
g = sns.clustermap(corr, annot=True, fmt=".3f", cmap="RdYlBu_r",
                   vmin=0.8, vmax=1.0, figsize=(8, 7),
                   row_colors=row_colors, col_colors=row_colors,
                   linewidths=0.5, annot_kws={"size": 8})
g.fig.suptitle("Sample Correlation Heatmap (Chr6)", y=1.01, fontsize=13, fontweight="bold")
plt.savefig(os.path.join(OUT_DIR, "sample_correlation_heatmap.png"), dpi=150, bbox_inches="tight")
plt.close()

# ─────────────────────────────────────────────────────────────────────────────
# FIGURE 7 — Top DE genes heatmap
# ─────────────────────────────────────────────────────────────────────────────
print("[7/7] Top DE genes heatmap...")
de_sig = de.dropna(subset=["padj"]).query("padj < 0.05 and abs(log2FoldChange) >= 1")
de_sig = de_sig.sort_values("padj")
top_n  = min(30, len(de_sig))

if top_n < 5:
    print(f"  Only {top_n} significant genes — skipping heatmap.")
else:
    top_genes = de_sig["gene_id"].head(top_n).tolist()
    heat_data = log_mat.loc[log_mat.index.isin(top_genes), samples]
    # Z-score per gene
    z_data = heat_data.subtract(heat_data.mean(axis=1), axis=0).divide(
             heat_data.std(axis=1).replace(0, 1),  axis=0)
    z_data = z_data.loc[top_genes]

    col_colors = pd.Series([COLORS[cond_map[s]] for s in samples], index=samples)
    g = sns.clustermap(z_data, cmap="RdBu_r", center=0, vmin=-2.5, vmax=2.5,
                       col_colors=col_colors, figsize=(9, max(8, top_n * 0.35)),
                       linewidths=0.3, yticklabels=True,
                       col_cluster=True, row_cluster=True)
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("gene_id", fontsize=9)
    g.fig.suptitle(f"Top {top_n} Differentially Expressed Genes (Z-score, Chr6)",
                   y=1.01, fontsize=12, fontweight="bold")
    plt.savefig(os.path.join(OUT_DIR, "top_genes_heatmap.png"), dpi=150, bbox_inches="tight")
    plt.close()

# ── Summary ───────────────────────────────────────────────────────────────────
print("\n" + "=" * 50)
print(" All figures saved to: results/figures/")
print("=" * 50)
figs = sorted(os.listdir(OUT_DIR))
for f in figs:
    size = os.path.getsize(os.path.join(OUT_DIR, f))
    print(f"  {f:<45} {size/1024:.0f} KB")

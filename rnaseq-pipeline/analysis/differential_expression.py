#!/usr/bin/env python3
"""
Differential Expression Analysis using PyDESeq2
Author: Alex Foxton
Description: Takes featureCounts output, runs DESeq2 normalisation and
             differential expression, then produces publication-quality figures.
"""

import argparse
import os
import sys
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# ─────────────────────────────────────────────
# CONFIGURATION
# ─────────────────────────────────────────────
PADJ_THRESHOLD  = 0.05
LFC_THRESHOLD   = 1.0          # log2 fold-change cutoff
MIN_COUNT       = 10           # filter genes with fewer counts
PALETTE         = {
    "up":         "#E63946",   # upregulated
    "down":       "#457B9D",   # downregulated
    "ns":         "#ADB5BD",   # not significant
}
FIGURE_DPI      = 150
plt.rcParams.update({
    "font.family":      "DejaVu Sans",
    "axes.spines.top":  False,
    "axes.spines.right":False,
    "figure.dpi":       FIGURE_DPI,
})


# ─────────────────────────────────────────────
# DATA LOADING
# ─────────────────────────────────────────────

def load_counts(path: str) -> pd.DataFrame:
    """Load featureCounts output and return a clean gene x sample matrix."""
    df = pd.read_csv(path, sep="\t", comment="#", index_col=0)
    # featureCounts includes Chr/Start/End/Strand/Length columns — drop them
    meta_cols = ["Chr", "Start", "End", "Strand", "Length"]
    df = df.drop(columns=[c for c in meta_cols if c in df.columns])
    # Strip path prefixes from column names (featureCounts uses full BAM paths)
    df.columns = [os.path.basename(c).replace("Aligned.sortedByCoord.out.bam", "") for c in df.columns]
    return df.astype(int)


def load_metadata(path: str) -> pd.DataFrame:
    """Load sample metadata CSV with at minimum 'sample' and 'condition' columns."""
    meta = pd.read_csv(path, index_col=0)
    required = {"condition"}
    missing = required - set(meta.columns)
    if missing:
        raise ValueError(f"Metadata missing required columns: {missing}")
    return meta


def filter_low_counts(counts: pd.DataFrame, min_count: int = MIN_COUNT) -> pd.DataFrame:
    """Remove genes where total counts across all samples < min_count."""
    mask = counts.sum(axis=1) >= min_count
    n_removed = (~mask).sum()
    print(f"  Filtered {n_removed} low-count genes ({mask.sum()} remain)")
    return counts[mask]


# ─────────────────────────────────────────────
# DESeq2 ANALYSIS
# ─────────────────────────────────────────────

def run_deseq2(counts: pd.DataFrame, metadata: pd.DataFrame) -> tuple:
    """Run DESeq2 normalisation and Wald test. Returns (dds, results_df)."""
    # PyDESeq2 expects samples as rows, genes as columns
    counts_T = counts.T
    # Align sample order
    counts_T = counts_T.loc[metadata.index]

    print("  Building DESeq2 dataset...")
    dds = DeseqDataSet(
        counts=counts_T,
        metadata=metadata,
        design="~condition",
        refit_cooks=True,
        n_cpus=4,
    )

    print("  Estimating size factors (normalisation)...")
    dds.fit_size_factors()

    print("  Estimating dispersions...")
    dds.fit_genewise_dispersions()
    dds.fit_dispersion_trend()
    dds.fit_MAP_dispersions()

    print("  Running Wald test...")
    dds.fit_LFC()

    print("  Refitting Cook's outliers...")
    dds.refit()

    conditions = metadata["condition"].unique()
    contrast = ["condition", str(conditions[1]), str(conditions[0])]
    stat_res = DeseqStats(dds, contrast=contrast, alpha=PADJ_THRESHOLD)
    stat_res.summary()   # runs Wald test + BH adjustment, populates results_df

    results = stat_res.results_df.copy()
    results["gene"] = results.index
    results = results.reset_index(drop=True)

    # Classify genes
    results["regulation"] = "ns"
    sig = results["padj"] < PADJ_THRESHOLD
    results.loc[sig & (results["log2FoldChange"] >= LFC_THRESHOLD),  "regulation"] = "up"
    results.loc[sig & (results["log2FoldChange"] <= -LFC_THRESHOLD), "regulation"] = "down"

    return dds, results


# ─────────────────────────────────────────────
# FIGURES
# ─────────────────────────────────────────────

def plot_volcano(results: pd.DataFrame, outdir: str):
    """Volcano plot: log2FC vs -log10(padj)."""
    fig, ax = plt.subplots(figsize=(8, 6))

    df = results.copy()
    df["neg_log10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

    colors = df["regulation"].map(PALETTE)
    ax.scatter(df["log2FoldChange"], df["neg_log10_padj"],
               c=colors, alpha=0.6, s=18, linewidths=0)

    # Threshold lines
    ax.axhline(-np.log10(PADJ_THRESHOLD), color="grey", lw=0.8, ls="--", alpha=0.7)
    ax.axvline( LFC_THRESHOLD,            color="grey", lw=0.8, ls="--", alpha=0.7)
    ax.axvline(-LFC_THRESHOLD,            color="grey", lw=0.8, ls="--", alpha=0.7)

    # Top 10 significant genes labelled
    top = df[df["regulation"] != "ns"].nsmallest(10, "padj")
    for _, row in top.iterrows():
        ax.annotate(row["gene"], (row["log2FoldChange"], row["neg_log10_padj"]),
                    fontsize=6, alpha=0.85,
                    xytext=(3, 3), textcoords="offset points")

    # Legend
    patches = [mpatches.Patch(color=v, label=k.capitalize()) for k, v in PALETTE.items()]
    ax.legend(handles=patches, frameon=False, fontsize=9)

    n_up   = (df["regulation"] == "up").sum()
    n_down = (df["regulation"] == "down").sum()
    ax.set_title(f"Volcano Plot  |  ↑{n_up} up  ↓{n_down} down  "
                 f"(padj<{PADJ_THRESHOLD}, |LFC|>{LFC_THRESHOLD})", fontsize=11)
    ax.set_xlabel("log₂ Fold Change", fontsize=10)
    ax.set_ylabel("−log₁₀(adjusted p-value)", fontsize=10)

    plt.tight_layout()
    path = os.path.join(outdir, "volcano_plot.png")
    plt.savefig(path, dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {path}")


def plot_heatmap(dds, results: pd.DataFrame, outdir: str, top_n: int = 50):
    """Heatmap of top differentially expressed genes (Z-score normalised)."""
    sig_genes = (results[results["regulation"] != "ns"]
                 .nsmallest(top_n, "padj")["gene"].tolist())
    if not sig_genes:
        print("  No significant genes for heatmap — skipping")
        return

    # Get normalised counts from dds
    norm_counts = pd.DataFrame(
        dds.layers["normed_counts"],
        index=dds.obs_names,
        columns=dds.var_names
    ).T

    heat_df = norm_counts.loc[norm_counts.index.isin(sig_genes)]
    # Z-score across samples
    heat_z = heat_df.apply(stats.zscore, axis=1, result_type="broadcast")

    # Colour-code columns by condition
    condition_colors = dds.obs["condition"].map(
        {"control": "#457B9D", "treated": "#E63946"}
    )

    fig_h = max(8, len(sig_genes) * 0.2)
    g = sns.clustermap(
        heat_z,
        cmap="RdBu_r",
        center=0,
        col_colors=condition_colors,
        yticklabels=len(sig_genes) <= 60,
        xticklabels=True,
        figsize=(10, fig_h),
        dendrogram_ratio=0.1,
        cbar_pos=(0.02, 0.8, 0.03, 0.15),
    )
    g.ax_heatmap.set_title(f"Top {len(sig_genes)} DE Genes (Z-score)", pad=12)
    g.ax_heatmap.set_xlabel("Sample")
    g.ax_heatmap.set_ylabel("Gene")

    path = os.path.join(outdir, "heatmap.png")
    plt.savefig(path, dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {path}")


def plot_pca(dds, outdir: str):
    """PCA of normalised counts coloured by condition."""
    norm_counts = pd.DataFrame(
        dds.layers["normed_counts"],
        index=dds.obs_names,
        columns=dds.var_names
    )
    # log1p transform, then PCA
    log_counts = np.log1p(norm_counts)
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler

    scaled = StandardScaler().fit_transform(log_counts)
    pca    = PCA(n_components=2)
    coords = pca.fit_transform(scaled)
    var_exp = pca.explained_variance_ratio_ * 100

    conditions = dds.obs["condition"]
    color_map  = {"control": "#457B9D", "treated": "#E63946"}

    fig, ax = plt.subplots(figsize=(7, 5))
    for cond, grp in conditions.groupby(conditions):
        idx = grp.index
        row_idx = [list(dds.obs_names).index(s) for s in idx]
        ax.scatter(coords[row_idx, 0], coords[row_idx, 1],
                   label=cond, color=color_map.get(cond, "grey"),
                   s=80, edgecolors="white", linewidths=0.5, zorder=3)
        for s, r in zip(idx, row_idx):
            ax.annotate(s, (coords[r, 0], coords[r, 1]),
                        fontsize=7, xytext=(4, 4), textcoords="offset points")

    ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}% variance)", fontsize=10)
    ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}% variance)", fontsize=10)
    ax.set_title("PCA of Normalised Counts", fontsize=11)
    ax.legend(frameon=False, fontsize=9)
    ax.axhline(0, color="grey", lw=0.5, alpha=0.5)
    ax.axvline(0, color="grey", lw=0.5, alpha=0.5)

    plt.tight_layout()
    path = os.path.join(outdir, "pca_plot.png")
    plt.savefig(path, dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {path}")


def plot_ma(results: pd.DataFrame, outdir: str):
    """MA plot: mean expression vs log2 fold change."""
    fig, ax = plt.subplots(figsize=(7, 5))

    df = results.copy()
    colors = df["regulation"].map(PALETTE)
    ax.scatter(np.log10(df["baseMean"] + 1), df["log2FoldChange"],
               c=colors, alpha=0.5, s=14, linewidths=0)

    ax.axhline(0,             color="black", lw=0.8)
    ax.axhline( LFC_THRESHOLD, color="grey",  lw=0.8, ls="--", alpha=0.7)
    ax.axhline(-LFC_THRESHOLD, color="grey",  lw=0.8, ls="--", alpha=0.7)

    patches = [mpatches.Patch(color=v, label=k.capitalize()) for k, v in PALETTE.items()]
    ax.legend(handles=patches, frameon=False, fontsize=9)
    ax.set_xlabel("log₁₀(mean expression + 1)", fontsize=10)
    ax.set_ylabel("log₂ Fold Change", fontsize=10)
    ax.set_title("MA Plot", fontsize=11)

    plt.tight_layout()
    path = os.path.join(outdir, "ma_plot.png")
    plt.savefig(path, dpi=FIGURE_DPI, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {path}")


# ─────────────────────────────────────────────
# HTML REPORT
# ─────────────────────────────────────────────

def generate_report(results: pd.DataFrame, outdir: str):
    """Write a self-contained HTML summary report."""
    n_up   = (results["regulation"] == "up").sum()
    n_down = (results["regulation"] == "down").sum()
    n_ns   = (results["regulation"] == "ns").sum()

    top_table = (results[results["regulation"] != "ns"]
                 .nsmallest(20, "padj")
                 [["gene", "baseMean", "log2FoldChange", "pvalue", "padj", "regulation"]]
                 .round({"baseMean": 1, "log2FoldChange": 3, "pvalue": 6, "padj": 6})
                 .to_html(index=False, classes="table", border=0))

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>RNA-Seq DE Analysis Report</title>
<style>
  body  {{ font-family: Arial, sans-serif; max-width: 1000px; margin: 40px auto; color: #333; }}
  h1   {{ color: #1A3A5C; border-bottom: 3px solid #2E75B6; padding-bottom: 8px; }}
  h2   {{ color: #2E75B6; margin-top: 36px; }}
  .stats {{ display: flex; gap: 24px; margin: 20px 0; }}
  .card  {{ background: #EBF2FA; border-radius: 8px; padding: 16px 24px; text-align: center; }}
  .card .n  {{ font-size: 2em; font-weight: bold; color: #1A3A5C; }}
  .card .label {{ font-size: 0.9em; color: #555; }}
  .up   {{ color: #E63946; font-weight: bold; }}
  .down {{ color: #457B9D; font-weight: bold; }}
  .ns   {{ color: #ADB5BD; }}
  table.table {{ border-collapse: collapse; width: 100%; font-size: 0.88em; }}
  table.table th {{ background: #1A3A5C; color: white; padding: 8px 12px; text-align: left; }}
  table.table td {{ padding: 6px 12px; border-bottom: 1px solid #eee; }}
  table.table tr:hover {{ background: #f5f9ff; }}
  img   {{ max-width: 100%; border-radius: 6px; margin: 12px 0; box-shadow: 0 2px 8px rgba(0,0,0,0.1); }}
  .params {{ background: #f8f8f8; border-left: 4px solid #2E75B6; padding: 12px 16px; font-size: 0.9em; }}
  code  {{ background: #eee; padding: 2px 5px; border-radius: 3px; }}
</style>
</head>
<body>
<h1>🧬 RNA-Seq Differential Expression Report</h1>
<p>Generated by the <strong>rnaseq-pipeline</strong> · Alex Foxton</p>

<div class="params">
  <strong>Parameters:</strong>
  adjusted p-value threshold: <code>{PADJ_THRESHOLD}</code> &nbsp;|&nbsp;
  |log₂FC| threshold: <code>{LFC_THRESHOLD}</code> &nbsp;|&nbsp;
  minimum count filter: <code>{MIN_COUNT}</code>
</div>

<h2>Summary</h2>
<div class="stats">
  <div class="card"><div class="n up">{n_up}</div><div class="label">Upregulated</div></div>
  <div class="card"><div class="n down">{n_down}</div><div class="label">Downregulated</div></div>
  <div class="card"><div class="n ns">{n_ns}</div><div class="label">Not significant</div></div>
  <div class="card"><div class="n">{len(results)}</div><div class="label">Total genes tested</div></div>
</div>

<h2>Volcano Plot</h2>
<img src="figures/volcano_plot.png" alt="Volcano Plot">

<h2>MA Plot</h2>
<img src="figures/ma_plot.png" alt="MA Plot">

<h2>PCA</h2>
<img src="figures/pca_plot.png" alt="PCA Plot">

<h2>Heatmap — Top DE Genes</h2>
<img src="figures/heatmap.png" alt="Heatmap">

<h2>Top 20 Differentially Expressed Genes</h2>
{top_table}

</body>
</html>"""

    path = os.path.join(outdir, "de_analysis_report.html")
    with open(path, "w") as f:
        f.write(html)
    print(f"  Saved: {path}")


# ─────────────────────────────────────────────
# MAIN
# ─────────────────────────────────────────────

def parse_args():
    p = argparse.ArgumentParser(description="DESeq2 differential expression analysis")
    p.add_argument("--counts",   required=True, help="featureCounts output file")
    p.add_argument("--metadata", required=True, help="Sample metadata CSV (index=sample, col=condition)")
    p.add_argument("--outdir",   default=".",   help="Output directory")
    p.add_argument("--padj",     type=float, default=PADJ_THRESHOLD)
    p.add_argument("--lfc",      type=float, default=LFC_THRESHOLD)
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    fig_dir = os.path.join(args.outdir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    print("\n━━━ Loading data ━━━")
    counts   = load_counts(args.counts)
    metadata = load_metadata(args.metadata)
    print(f"  Counts matrix : {counts.shape[0]} genes × {counts.shape[1]} samples")
    print(f"  Metadata      : {len(metadata)} samples")

    print("\n━━━ Filtering low-count genes ━━━")
    counts = filter_low_counts(counts, MIN_COUNT)

    print("\n━━━ Running DESeq2 ━━━")
    dds, results = run_deseq2(counts, metadata)

    print("\n━━━ Saving results ━━━")
    out_csv = os.path.join(args.outdir, "de_results.csv")
    results.to_csv(out_csv, index=False)
    print(f"  Saved: {out_csv}")

    print("\n━━━ Generating figures ━━━")
    plot_volcano(results, fig_dir)
    plot_ma(results, fig_dir)
    plot_pca(dds, fig_dir)
    plot_heatmap(dds, results, fig_dir)

    print("\n━━━ Generating HTML report ━━━")
    generate_report(results, args.outdir)

    n_up   = (results["regulation"] == "up").sum()
    n_down = (results["regulation"] == "down").sum()
    print(f"\n✅ Done — {n_up} upregulated, {n_down} downregulated genes")
    print(f"   Report: {args.outdir}/de_analysis_report.html\n")


if __name__ == "__main__":
    main()

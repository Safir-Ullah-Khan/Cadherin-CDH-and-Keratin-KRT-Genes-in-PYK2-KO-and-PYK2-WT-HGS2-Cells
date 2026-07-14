"""
PYK2-dependent cadherin, protocadherin, and keratin expression analysis
========================================================================

Analyzes bulk RNA-seq data from the HGS2 murine ovarian cancer cell model
to identify cadherin (Cdh), protocadherin (Pcdh), keratin (Krt), and EMT
marker genes whose expression depends on PYK2 kinase activity.

Model system (4 genotypes, n=3 biological replicates each):
    - HGS2   : parental cell line
    - M38WT  : PYK2-KO cells re-expressing wild-type PYK2
    - M38KO  : PYK2 knockout
    - M38457 : PYK2-KO cells re-expressing kinase-dead PYK2 (K457A mutant)

Data source: Novogene bulk RNA-seq delivery (gene-level FPKM matrix +
DESeq2-derived pairwise differential expression tables).

Author: [add your name]
Repository: [add your GitHub repo name/URL]
"""

import os
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib as mpl
from scipy import stats


# ----------------------------------------------------------------------
# CONFIGURATION
# ----------------------------------------------------------------------

# Base path to the unzipped Novogene result folder.
# Update this to match your local/EC2 directory structure.
BASE_DIR = (
    "03.Result_X202SC24122267-Z01-F001_Mus_musculus/"
    "Result_X202SC24122267-Z01-F001_Mus_musculus"
)

FPKM_PATH = f"{BASE_DIR}/3.Quant/1.Count/gene_fpkm.xls"
DEG_KOvsWT_PATH = f"{BASE_DIR}/4.Differential/1.deglist/M38WTvsM38KO/M38WTvsM38KO_deg_all.xls"
DEG_K457AvsWT_PATH = f"{BASE_DIR}/4.Differential/1.deglist/M38K457AvsM38WT/M38K457AvsM38WT_deg_all.xls"
DEG_KOvsHGS2_PATH = f"{BASE_DIR}/4.Differential/1.deglist/M38KOvsHGS2/M38KOvsHGS2_deg_all.xls"

OUTPUT_DIR = "pyk2_cdh_krt_outputs"

SAMPLE_COLS = [
    "HGS2A", "HGS2B", "HGS2C",
    "M38WTA", "M38WTB", "M38WTC",
    "M38KOA", "M38KOB", "M38KOC",
    "M38457A", "M38457B", "M38457C",
]

GROUP_MAP = {
    "HGS2": ["HGS2A", "HGS2B", "HGS2C"],
    "WT": ["M38WTA", "M38WTB", "M38WTC"],
    "KO": ["M38KOA", "M38KOB", "M38KOC"],
    "K457A": ["M38457A", "M38457B", "M38457C"],
}

# Gene family regex: classical cadherins, protocadherins, keratins, Cdhr
FAMILY_PATTERN = r"^(Cdh\d+.*|Pcdh.*|Krt\d+.*|Cdhr\d*)$"

# Explicit EMT transcription factor / mesenchymal marker genes
EMT_MARKERS = ["Vim", "Fn1", "Snai1", "Snai2", "Zeb1", "Zeb2", "Twist1"]

SIG_PADJ_THRESHOLD = 0.05

# Plot styling
mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["text.color"] = "black"
mpl.rcParams["axes.labelcolor"] = "black"
mpl.rcParams["xtick.color"] = "black"
mpl.rcParams["ytick.color"] = "black"


# ----------------------------------------------------------------------
# STEP 1: LOAD DATA
# ----------------------------------------------------------------------

def load_data():
    """Load the FPKM expression matrix and pairwise DEG tables."""
    fpkm = pd.read_csv(FPKM_PATH, sep="\t")
    deg_kovswt = pd.read_csv(DEG_KOvsWT_PATH, sep="\t")

    print("=== DATA SOURCE FILES ===")
    print(f"Expression matrix : {FPKM_PATH}")
    print(f"KO vs WT DEG table: {DEG_KOvsWT_PATH}")
    print(f"Expression matrix shape: {fpkm.shape}")
    print(f"DEG table shape        : {deg_kovswt.shape}\n")

    return fpkm, deg_kovswt


# ----------------------------------------------------------------------
# STEP 2: IDENTIFY GENE FAMILY MEMBERS AND MERGE WITH SIGNIFICANCE
# ----------------------------------------------------------------------

def build_family_expression_table(fpkm, deg_kovswt):
    """
    Find all Cdh/Pcdh/Krt family genes (+ EMT markers) present in the
    dataset, and merge their FPKM values with KO-vs-WT significance stats.
    """
    family_genes = (
        fpkm[fpkm["gene_name"].str.match(FAMILY_PATTERN, case=False, na=False)]
        ["gene_name"].tolist()
    )
    emt_present = [g for g in EMT_MARKERS if g in fpkm["gene_name"].values]
    emt_missing = [g for g in EMT_MARKERS if g not in fpkm["gene_name"].values]

    all_genes = sorted(set(family_genes)) + emt_present

    print(f"Cdh/Pcdh/Krt family genes found : {len(family_genes)}")
    print(f"EMT markers found in dataset    : {emt_present}")
    print(f"EMT markers NOT found in dataset: {emt_missing}\n")

    expr = fpkm[fpkm["gene_name"].isin(all_genes)][["gene_id", "gene_name"] + SAMPLE_COLS]
    sig_stats = deg_kovswt[["gene_id", "log2FoldChange", "pvalue", "padj"]]
    expr_full = expr.merge(sig_stats, on="gene_id", how="left").sort_values("gene_name")

    return expr_full


def filter_down_in_ko(expr_full):
    """
    Filter to genes significantly reduced in KO relative to WT.

    Sign convention: log2FoldChange is from the M38WTvsM38KO comparison,
    so a POSITIVE log2FoldChange means higher expression in WT (i.e.
    lower / down in KO).
    """
    down_in_ko = expr_full[
        (expr_full["padj"] < SIG_PADJ_THRESHOLD) & (expr_full["log2FoldChange"] > 0)
    ].copy()
    down_in_ko = down_in_ko.sort_values("padj")

    print(f"Genes significantly DOWN in KO (PYK2-dependent): {down_in_ko.shape[0]}")
    print(down_in_ko[["gene_name", "log2FoldChange", "padj"]].to_string(index=False))

    return down_in_ko


# ----------------------------------------------------------------------
# STEP 3: SAVE EXCEL OUTPUTS
# ----------------------------------------------------------------------

def save_excel_outputs(expr_full, down_in_ko, expr_avg):
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    expr_full.to_excel(f"{OUTPUT_DIR}/ALL_Cdh_Pcdh_Krt_genes_full_expression.xlsx", index=False)
    down_in_ko.to_excel(f"{OUTPUT_DIR}/Down_in_KO_only_REPLICATES.xlsx", index=False)
    expr_avg.to_excel(f"{OUTPUT_DIR}/Down_in_KO_only_COMBINED_averaged.xlsx")

    print(f"\nExcel outputs saved to: {OUTPUT_DIR}/")


# ----------------------------------------------------------------------
# STEP 4: HEATMAPS
# ----------------------------------------------------------------------

def zscore_rows(df):
    """Row-wise (per-gene) z-score normalization."""
    values = df.values.astype(float)
    row_mean = values.mean(axis=1, keepdims=True)
    row_std = values.std(axis=1, keepdims=True)
    z = (values - row_mean) / row_std
    return pd.DataFrame(z, index=df.index, columns=df.columns)


def plot_replicate_heatmap(down_in_ko):
    """Heatmap with all 12 individual replicate samples as columns."""
    heatmap_data = down_in_ko.set_index("gene_name")[SAMPLE_COLS]
    z_df = zscore_rows(heatmap_data)

    fig, ax = plt.subplots(figsize=(9, len(z_df) * 0.32 + 1.5))
    sns.heatmap(
        z_df, cmap="RdBu_r", center=0, linewidths=0.4, linecolor="white",
        cbar_kws={"label": "z-score (FPKM)", "shrink": 0.6},
        yticklabels=True, xticklabels=True, ax=ax,
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=90, fontsize=10)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=10, fontweight="bold", style="italic")
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title(f"Cdh/Pcdh/Krt genes down in PYK2-KO (n={len(z_df)})",
                 fontsize=13, fontweight="bold", pad=12)
    for x in [3, 6, 9]:
        ax.axvline(x, color="black", linewidth=1.5)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/Down_in_KO_heatmap_REPLICATES.png", dpi=300, bbox_inches="tight", facecolor="white")
    plt.savefig(f"{OUTPUT_DIR}/Down_in_KO_heatmap_REPLICATES.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved replicate-level heatmap (PNG + PDF)")

    return heatmap_data


def plot_combined_heatmap(heatmap_data):
    """Heatmap with replicates averaged into one column per genotype."""
    expr_avg = pd.DataFrame({grp: heatmap_data[cols].mean(axis=1) for grp, cols in GROUP_MAP.items()})
    expr_avg = expr_avg[["HGS2", "WT", "KO", "K457A"]]

    z_avg_df = zscore_rows(expr_avg)
    n_genes = len(z_avg_df)

    fig, ax = plt.subplots(figsize=(4.2, n_genes * 0.32))
    sns.heatmap(
        z_avg_df, cmap="RdBu_r", center=0, linewidths=0.5, linecolor="white",
        square=True,
        cbar_kws={"label": "z-score (FPKM)", "shrink": 0.5, "aspect": 15, "pad": 0.03},
        yticklabels=True, xticklabels=True, ax=ax,
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=11, fontweight="bold")
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=10, fontweight="bold", style="italic", rotation=0)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_title(f"PYK2-dependent genes\n(down in KO, n={n_genes})", fontsize=12, fontweight="bold", pad=10)

    plt.tight_layout()
    plt.savefig(f"{OUTPUT_DIR}/Down_in_KO_heatmap_COMBINED.png", dpi=300, bbox_inches="tight", facecolor="white")
    plt.savefig(f"{OUTPUT_DIR}/Down_in_KO_heatmap_COMBINED.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved combined (genotype-averaged) heatmap (PNG + PDF)")

    return expr_avg


# ----------------------------------------------------------------------
# STEP 5: TARGETED GENE BAR PLOTS WITH STATISTICS (Cdh1, Krt8, Krt19)
# ----------------------------------------------------------------------

def plot_targeted_barplots(fpkm, genes=("Cdh1", "Krt8", "Krt19")):
    """
    Bar plots (mean +/- SEM) with individual replicate points and an
    unpaired two-tailed t-test, comparing WT vs KO for the given genes.
    """
    wt_cols = GROUP_MAP["WT"]
    ko_cols = GROUP_MAP["KO"]

    fig, axes = plt.subplots(1, len(genes), figsize=(3.6 * len(genes), 4.5))
    if len(genes) == 1:
        axes = [axes]

    colors = {"WT": "#3B6FA0", "KO": "#C0392B"}
    rng = np.random.default_rng(42)

    for ax, gene in zip(axes, genes):
        row = fpkm[fpkm["gene_name"] == gene]
        wt_vals = row[wt_cols].values.flatten().astype(float)
        ko_vals = row[ko_cols].values.flatten().astype(float)

        means = [wt_vals.mean(), ko_vals.mean()]
        sems = [wt_vals.std(ddof=1) / np.sqrt(len(wt_vals)),
                ko_vals.std(ddof=1) / np.sqrt(len(ko_vals))]

        ax.bar([0, 1], means, yerr=sems, capsize=6, width=0.6,
               color=[colors["WT"], colors["KO"]], edgecolor="black", linewidth=1.3,
               error_kw={"elinewidth": 1.5, "capthick": 1.5})

        jitter_wt = rng.uniform(-0.08, 0.08, size=len(wt_vals))
        jitter_ko = rng.uniform(-0.08, 0.08, size=len(ko_vals))
        ax.scatter(np.zeros(len(wt_vals)) + jitter_wt, wt_vals, color="black", s=35, zorder=3, alpha=0.85)
        ax.scatter(np.ones(len(ko_vals)) + jitter_ko, ko_vals, color="black", s=35, zorder=3, alpha=0.85)

        _, pval = stats.ttest_ind(wt_vals, ko_vals)
        if pval < 0.0001:
            sig = "****"
        elif pval < 0.001:
            sig = "***"
        elif pval < 0.01:
            sig = "**"
        elif pval < 0.05:
            sig = "*"
        else:
            sig = "ns"

        y_max = max(wt_vals.max(), ko_vals.max())
        y_bar = y_max * 1.15
        ax.plot([0, 0, 1, 1], [y_bar, y_bar * 1.05, y_bar * 1.05, y_bar], color="black", linewidth=1.2)
        ax.text(0.5, y_bar * 1.08, f"{sig}\np = {pval:.2e}", ha="center", va="bottom",
                fontsize=10, fontweight="bold")

        ax.set_xticks([0, 1])
        ax.set_xticklabels(["WT", "KO"], fontsize=13, fontweight="bold")
        ax.set_ylabel("FPKM", fontsize=12, fontweight="bold")
        ax.set_title(gene, fontsize=15, fontweight="bold", style="italic", pad=10)
        ax.set_ylim(0, y_bar * 1.35)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(labelsize=11)

    plt.tight_layout()
    fname = "_".join(genes)
    plt.savefig(f"{OUTPUT_DIR}/{fname}_WTvsKO_barplot.png", dpi=300, bbox_inches="tight", facecolor="white")
    plt.savefig(f"{OUTPUT_DIR}/{fname}_WTvsKO_barplot.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved targeted bar plot for {genes} (PNG + PDF)")


# ----------------------------------------------------------------------
# MAIN
# ----------------------------------------------------------------------

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    fpkm, deg_kovswt = load_data()
    expr_full = build_family_expression_table(fpkm, deg_kovswt)
    down_in_ko = filter_down_in_ko(expr_full)

    heatmap_data = plot_replicate_heatmap(down_in_ko)
    expr_avg = plot_combined_heatmap(heatmap_data)

    save_excel_outputs(expr_full, down_in_ko, expr_avg)

    plot_targeted_barplots(fpkm, genes=("Cdh1", "Krt8", "Krt19"))

    print("\nAnalysis complete. All outputs saved to:", OUTPUT_DIR)


if __name__ == "__main__":
    main()

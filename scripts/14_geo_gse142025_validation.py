#!/usr/bin/env python3
"""
14_geo_gse142025_validation.py
External human kidney biopsy validation in GSE142025 (Fan et al., bulk RNA-seq;
Normal control vs. Early Diabetic Nephropathy vs. Advanced Diabetic Nephropathy, n=36).
Evaluates Kruskal-Wallis across 3 stages and Mann-Whitney U (Advanced_DN vs Normal),
and generates Nature-style Figure 7.
"""

import gzip
import os
import tarfile
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import kruskal, mannwhitneyu

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

NPG_PALETTE = {"Control": "#4DBBD5", "Early_DN": "#F39B7F", "Advanced_DN": "#E64B35"}


def calc_bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    fdr = np.minimum.accumulate((pvals[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty_like(fdr)
    out[order] = np.minimum(fdr, 1.0)
    return out


def parse_gse142025_meta(matrix_gz):
    gsms, groups = [], []
    with gzip.open(matrix_gz, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1") and "group:" in line:
                groups = [x.strip('"').replace("group: ", "").strip() for x in line.rstrip("\r\n").split("\t")[1:]]
    return pd.DataFrame({"gsm": gsms, "group": groups})


def main():
    os.makedirs("results/tables", exist_ok=True)
    os.makedirs("results/figures", exist_ok=True)

    meta = parse_gse142025_meta("data/raw/GEO_Validation/GSE142025_series_matrix.txt.gz")
    print("GSE142025 sample counts:", meta["group"].value_counts().to_dict())

    target_genes = [
        "FAP", "ITGAV", "TNFSF10", "MMP7", "SELENOP", "NPPB", "WFIKKN1",
        "HAVCR1", "ITGAM", "HRC", "PTPRF", "ITGA11", "MEP1B", "CKB", "CDA", "ADGRE2", "SKAP1"
    ]
    target_set = set(target_genes)
    gsm_to_grp = dict(zip(meta["gsm"], meta["group"]))

    expr_dict = {}
    with tarfile.open("data/raw/GEO_Validation/GSE142025_RAW.tar", "r") as tf:
        for m in tf.getmembers():
            gsm = os.path.basename(m.name).split("_")[0]
            if gsm not in gsm_to_grp:
                continue
            with gzip.open(tf.extractfile(m), "rt", encoding="utf-8", errors="replace") as f:
                _ = f.readline()
                sample_vals = {}
                for line in f:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) >= 2 and parts[0] in target_set:
                        try:
                            sample_vals[parts[0]] = float(parts[1])
                        except ValueError:
                            continue
                expr_dict[gsm] = sample_vals

    expr_df = pd.DataFrame.from_dict(expr_dict, orient="index")
    expr_df["gsm"] = expr_df.index
    full_df = meta.merge(expr_df, on="gsm", how="inner")

    # Statistical tests
    stat_rows = []
    for g in [x for x in target_genes if x in full_df.columns]:
        v_norm = full_df[full_df["group"] == "Control"][g].dropna().values
        v_early = full_df[full_df["group"] == "Early_DN"][g].dropna().values
        v_adv = full_df[full_df["group"] == "Advanced_DN"][g].dropna().values
        _, p_kw = kruskal(v_norm, v_early, v_adv)
        _, p_adv = mannwhitneyu(v_adv, v_norm, alternative="two-sided")
        _, p_early = mannwhitneyu(v_early, v_norm, alternative="two-sided")
        stat_rows.append({
            "gene_symbol": g,
            "mean_Normal": float(np.mean(v_norm)),
            "mean_Early_DN": float(np.mean(v_early)),
            "mean_Advanced_DN": float(np.mean(v_adv)),
            "diff_Adv_vs_Normal": float(np.mean(v_adv) - np.mean(v_norm)),
            "pval_Early_vs_Normal": float(p_early),
            "pval_Adv_vs_Normal": float(p_adv),
            "pval_kruskal_3group": float(p_kw),
        })

    stat_df = pd.DataFrame(stat_rows).sort_values("pval_kruskal_3group")
    stat_df["fdr_kruskal"] = calc_bh_fdr(stat_df["pval_kruskal_3group"].values)
    stat_df["fdr_adv_vs_norm"] = calc_bh_fdr(stat_df["pval_Adv_vs_Normal"].values)
    stat_out = "results/tables/geo_gse142025_validation_stats.csv"
    stat_df.to_csv(stat_out, index=False, encoding="utf-8-sig")
    print(f"\nSaved GSE142025 stats ({len(stat_df)} genes) -> {stat_out}")
    print(stat_df[["gene_symbol", "mean_Normal", "mean_Early_DN", "mean_Advanced_DN", "pval_Adv_vs_Normal", "pval_kruskal_3group", "fdr_kruskal"]].to_string(index=False))

    # Plot top 6 validated genes across Normal -> Early_DN -> Advanced_DN
    plot_genes = [g for g in ["MMP7", "FAP", "ITGAV", "TNFSF10", "HAVCR1", "ITGAM"] if g in full_df.columns]
    sns.set_style("ticks")
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 6.8))
    axes = axes.flatten()
    order = ["Control", "Early_DN", "Advanced_DN"]

    for idx_i, g in enumerate(plot_genes):
        ax = axes[idx_i]
        sns.boxplot(data=full_df, x="group", y=g, order=order, palette=NPG_PALETTE,
                    width=0.55, showfliers=False, linewidth=1.0, ax=ax)
        sns.stripplot(data=full_df, x="group", y=g, order=order, color="#222222",
                      size=3.8, alpha=0.65, jitter=0.18, ax=ax)
        row_s = stat_df[stat_df["gene_symbol"] == g].iloc[0]
        p_kw = row_s["pval_kruskal_3group"]
        fdr_kw = row_s["fdr_kruskal"]
        ax.set_title(f"{g}  (KW P={p_kw:.2e}, FDR={fdr_kw:.2e})", fontsize=9.8, fontweight="bold", pad=8)
        ax.set_xlabel("")
        ax.set_ylabel("Normalized Expression (log2)" if idx_i % 3 == 0 else "")
        ax.set_xticklabels(["Control\n(n=9)", "Early DN\n(n=6)", "Advanced DN\n(n=21)"], fontsize=8.5)
        sns.despine(ax=ax)

    fig.suptitle("External Human Kidney Biopsy Validation (GSE142025, n = 36 Donors)", fontsize=12, fontweight="bold", y=1.01)
    plt.tight_layout()
    plt.savefig("results/figures/fig7_geo_gse142025_validation.pdf", bbox_inches="tight")
    plt.savefig("results/figures/fig7_geo_gse142025_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Generated Figure 7 -> results/figures/fig7_geo_gse142025_validation.pdf/.png")


if __name__ == "__main__":
    main()

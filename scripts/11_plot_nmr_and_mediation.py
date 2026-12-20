#!/usr/bin/env python3
"""
11_plot_nmr_and_mediation.py
Generate publication-grade two-panel figure:
  Panel A: Bidirectional MR comparison of the 10 NMR metabolites on CKDGen uACR
           (Forward beta_IVW vs Reverse uACR -> Metabolite beta_IVW), clearly
           highlighting Tier 1 causal drivers (VLDL.L, VLDL.size) vs feedback lipids.
  Panel B: Two-step MR mediation proportions for TNFSF10 -> NMR Lipids -> CKDGen uACR.
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def main():
    os.makedirs("results/figures", exist_ok=True)
    fwd = pd.read_csv("results/tables/nmr_10metabolites_forward_mr.csv")
    rev = pd.read_csv("results/tables/nmr_10metabolites_reverse_mr.csv")
    med = pd.read_csv("results/tables/two_step_mediation_protein_nmr_results.csv")

    # Panel A: Merge Forward (Metabolite -> CKDGen_uACR) & Reverse (CKDGen_uACR -> Metabolite)
    fwd_u = fwd[fwd["outcome"] == "CKDGen_uACR"][["metabolite", "beta_ivw_re", "se_ivw_re", "pval_ivw_re", "fdr_ivw"]].copy()
    rev_u = rev[rev["reverse_exposure"] == "CKDGen_uACR"][["metabolite", "rev_beta_ivw", "rev_se_ivw", "rev_pval_ivw"]].copy()
    merged = fwd_u.merge(rev_u, on="metabolite", how="inner").sort_values("pval_ivw_re", ascending=True)

    sns.set_style("whitegrid")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.5), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Left: Bidirectional dumbbell / grouped CI plot on uACR
    y = np.arange(len(merged))[::-1]
    offset = 0.16

    ax1.axvline(0, color="gray", linestyle="--", linewidth=1)
    ax1.errorbar(
        merged["beta_ivw_re"], y + offset,
        xerr=1.96 * merged["se_ivw_re"],
        fmt="o", color="#d62728", ecolor="#d62728", elinewidth=1.6, capsize=3, markersize=6,
        label="Forward MR (Metabolite -> uACR)"
    )
    ax1.errorbar(
        merged["rev_beta_ivw"], y - offset,
        xerr=1.96 * merged["rev_se_ivw"],
        fmt="s", color="#1f77b4", ecolor="#1f77b4", elinewidth=1.6, capsize=3, markersize=5.5,
        label="Reverse MR (uACR -> Metabolite)"
    )

    for yi, (_, row) in zip(y, merged.iterrows()):
        tier_tag = ""
        if row["fdr_ivw"] < 0.05 and row["rev_pval_ivw"] >= 0.05:
            tier_tag = " [Tier 1 Causal]"
        elif row["fdr_ivw"] < 0.05 and row["rev_pval_ivw"] < 0.05:
            tier_tag = " [Feedback]"
        if tier_tag:
            ax1.text(
                max(row["beta_ivw_re"] + 1.96 * row["se_ivw_re"], row["rev_beta_ivw"] + 1.96 * row["rev_se_ivw"]) + 0.02,
                yi, tier_tag, va="center", ha="left", fontsize=8.5,
                color="#b22222" if "Tier 1" in tier_tag else "#333333",
                fontweight="bold" if "Tier 1" in tier_tag else "normal"
            )

    ax1.set_yticks(y)
    ax1.set_yticklabels(merged["metabolite"], fontsize=9.5, fontweight="bold")
    ax1.set_xlim(-0.25, 0.88)
    ax1.set_xlabel("IVW Effect Size (Beta, 95% CI)", fontsize=10)
    ax1.set_title("A. Bidirectional MR: NMR Metabolites & Albuminuria (uACR)", fontsize=11, pad=10)
    ax1.legend(loc="lower right", frameon=True, fontsize=8.5)
    sns.despine(ax=ax1)

    # Right: TNFSF10 -> NMR Mediator -> CKDGen_uACR mediation proportion
    tnf = med[(med["protein"] == "TNFSF10") & (med["outcome"] == "CKDGen_uACR")].sort_values("mediation_pct", ascending=True)
    y2 = np.arange(len(tnf))
    bars = ax2.barh(y2, tnf["mediation_pct"], color="#2ca02c", alpha=0.82, edgecolor="black", linewidth=0.6, height=0.55)
    for bi, (_, r) in zip(bars, tnf.iterrows()):
        ax2.text(
            r["mediation_pct"] + 0.5, bi.get_y() + bi.get_height() / 2,
            f"{r['mediation_pct']:.1f}% (P={r['pval_mediation']:.3g})",
            va="center", ha="left", fontsize=8.5, fontweight="bold"
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(tnf["mediator_metabolite"], fontsize=9.5, fontweight="bold")
    ax2.set_xlim(0, max(tnf["mediation_pct"]) + 9)
    ax2.set_xlabel("Proportion of TNFSF10 -> uACR Effect Mediated (%)", fontsize=10)
    ax2.set_title("B. Two-Step MR Mediation: TNFSF10 via NMR Traits", fontsize=11, pad=10)
    sns.despine(ax=ax2)

    plt.tight_layout()
    plt.savefig("results/figures/fig_nmr_bidirectional_and_mediation.pdf", bbox_inches="tight")
    plt.savefig("results/figures/fig_nmr_bidirectional_and_mediation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved results/figures/fig_nmr_bidirectional_and_mediation.pdf/.png")


if __name__ == "__main__":
    main()

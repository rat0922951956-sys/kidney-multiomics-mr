#!/usr/bin/env python3
"""
07_steiger_and_master_figures.py
Consolidate all 16-endpoint MR results (FinnGen R12 x7, CKDGen x4, Subproject B x5):
  1) Compute MR Z-score, 95% CI, and Steiger directionality R2 comparison
     (confirming cis-pQTL variance explained in protein >> variance in outcome)
  2) Save unified master table -> results/tables/master_mr_all_16_endpoints.csv
  3) Generate publication-grade Pan-Organ MR Z-score Heatmap
  4) Generate publication-grade Key Targets Forest Plot
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def approx_r2(beta, se, n):
    """Approximate variance explained R2 = z^2 / (z^2 + N)."""
    z2 = (beta / se) ** 2
    return z2 / (z2 + n)


def main():
    os.makedirs("results/tables", exist_ok=True)
    os.makedirs("results/figures", exist_ok=True)

    ivs = pd.read_csv("data/processed/renal_panel_ukbppp_cis_ivs.csv")
    iv_map = ivs.set_index("gene_symbol").to_dict("index")

    finn = pd.read_csv("results/tables/forward_cis_mr_17proteins_finngen.csv")
    finn["domain"] = "Kidney_Subtypes (FinnGen R12)"

    ckd = pd.read_csv("results/tables/forward_cis_mr_17proteins_ckdgen.csv")
    ckd["domain"] = "Kidney_Function_Slope (CKDGen)"

    subb = pd.read_csv("results/tables/subprojectB_cross_organ_mr_17proteins.csv")
    subb["domain"] = "Kidney-Brain_CKM (Subproject B)"

    # Approximate outcome sample sizes from downloaded manifests for Steiger R2 check
    outcome_n = {
        "FinnGen_CKD": 493235,
        "FinnGen_AKI": 488831,
        "FinnGen_DKD": 96530,
        "FinnGen_Glomerular": 500348,
        "FinnGen_IgAN": 500348,
        "FinnGen_Dialysis": 481880,
        "FinnGen_Transplant": 495350,
        "CKDGen_eGFRcrea": 1201909,
        "CKDGen_eGFRcys": 460826,
        "CKDGen_uACR": 564257,
        "CKDGen_eGFR_decline_adjDM": 343339,
        "Bellenguez_AD_Dementia": 487511,
        "HERMES_Heart_Failure": 977323,
        "BIG40_WMH_Volume": 32114,
        "BIG40_Left_Hippocampus": 33211,
        "BIG40_Right_Hippocampus": 33211,
    }

    master = pd.concat([finn, ckd, subb], ignore_index=True, sort=False)
    master["z_mr"] = master["beta_mr"] / master["se_mr"]

    # Compute Steiger R2 check: R2_exposure vs R2_outcome
    r2_exp_list, r2_out_list, steiger_ok = [], [], []
    for _, r in master.iterrows():
        iv = iv_map.get(r["exposure"])
        n_out = outcome_n.get(r["outcome"], 100000)
        if iv:
            r2_e = approx_r2(iv["beta"], iv["se"], iv["samplesize"])
            # Approximate SNP-outcome z = z_mr (identical for single-SNP Wald ratio)
            z_out = abs(r["z_mr"])
            r2_o = (z_out ** 2) / ((z_out ** 2) + n_out)
            r2_exp_list.append(r2_e)
            r2_out_list.append(r2_o)
            steiger_ok.append(bool(r2_e > r2_o))
        else:
            r2_exp_list.append(np.nan)
            r2_out_list.append(np.nan)
            steiger_ok.append(np.nan)

    master["r2_exposure"] = r2_exp_list
    master["r2_outcome"] = r2_out_list
    master["steiger_direction_correct"] = steiger_ok

    master_out = "results/tables/master_mr_all_16_endpoints.csv"
    master.sort_values("pval_mr").to_csv(master_out, index=False, encoding="utf-8-sig")
    print(f"Saved master MR table ({len(master)} rows) -> {master_out}")
    print("Steiger directionality passed:", master["steiger_direction_correct"].sum(), "/", len(master))

    # 1. Pan-Organ MR Z-score Heatmap
    outcome_order = [
        "CKDGen_eGFRcrea", "CKDGen_eGFRcys", "CKDGen_uACR", "CKDGen_eGFR_decline_adjDM",
        "FinnGen_CKD", "FinnGen_AKI", "FinnGen_DKD", "FinnGen_Glomerular",
        "FinnGen_IgAN", "FinnGen_Dialysis", "FinnGen_Transplant",
        "Bellenguez_AD_Dementia", "BIG40_WMH_Volume", "BIG40_Left_Hippocampus",
        "BIG40_Right_Hippocampus", "HERMES_Heart_Failure"
    ]
    piv_z = master.pivot_table(index="exposure", columns="outcome", values="z_mr", aggfunc="first")
    piv_p = master.pivot_table(index="exposure", columns="outcome", values="pval_mr", aggfunc="first")
    piv_fdr = master.pivot_table(index="exposure", columns="outcome", values="fdr_bh", aggfunc="first")

    cols_present = [c for c in outcome_order if c in piv_z.columns]
    piv_z = piv_z[cols_present]
    piv_p = piv_p[cols_present]
    piv_fdr = piv_fdr[cols_present]

    # Sort proteins by max |z|
    prot_order = piv_z.abs().max(axis=1).sort_values(ascending=False).index
    piv_z = piv_z.loc[prot_order]
    piv_p = piv_p.loc[prot_order]
    piv_fdr = piv_fdr.loc[prot_order]

    annot_mat = piv_z.copy().astype(object)
    for r in piv_z.index:
        for c in piv_z.columns:
            p = piv_p.loc[r, c]
            f = piv_fdr.loc[r, c]
            if pd.isna(p):
                annot_mat.loc[r, c] = ""
            elif pd.notna(f) and f < 0.05:
                annot_mat.loc[r, c] = "**"
            elif p < 0.05:
                annot_mat.loc[r, c] = "*"
            else:
                annot_mat.loc[r, c] = ""

    sns.set_style("white")
    fig, ax = plt.subplots(figsize=(14, 7.5))
    sns.heatmap(
        piv_z.fillna(0),
        cmap="RdBu_r",
        center=0,
        vmin=-4,
        vmax=4,
        annot=annot_mat,
        fmt="",
        linewidths=0.5,
        linecolor="#e0e0e0",
        cbar_kws={"label": "MR Z-score (Effect Direction & Strength)"},
        ax=ax,
    )
    # Add vertical dividers separating CKDGen | FinnGen | Subproject B
    ax.axvline(4, color="black", linewidth=1.8)
    ax.axvline(11, color="black", linewidth=1.8)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=40, ha="right", fontsize=9)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=10, fontweight="bold")
    ax.set_title(
        "Pan-Organ cis-MR Landscape: 17 Renal PANEL Proteins Across 16 Kidney, Brain & Heart Endpoints\n"
        "(** FDR < 0.05 within domain; * Nominal P < 0.05)",
        fontsize=12,
        pad=14,
    )
    ax.set_xlabel("Outcome Endpoint (CKDGen | FinnGen R12 | Subproject B Brain & Heart)", fontsize=10)
    ax.set_ylabel("Plasma Protein (UKB-PPP cis-pQTL)", fontsize=10)
    plt.tight_layout()
    plt.savefig("results/figures/fig_pan_organ_mr_heatmap.pdf", bbox_inches="tight")
    plt.savefig("results/figures/fig_pan_organ_mr_heatmap.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 2. Key Targets Forest Plot (all hits with pval_mr < 0.05)
    sig = master[master["pval_mr"] < 0.05].copy().sort_values("pval_mr", ascending=True)
    sig["label"] = sig["exposure"] + "  ->  " + sig["outcome"]
    sig["ci_low_b"] = sig["beta_mr"] - 1.96 * sig["se_mr"]
    sig["ci_high_b"] = sig["beta_mr"] + 1.96 * sig["se_mr"]

    fig, ax = plt.subplots(figsize=(9.5, max(5, 0.42 * len(sig))))
    y_pos = np.arange(len(sig))[::-1]
    colors = ["#d62728" if (pd.notna(f) and f < 0.05) else "#1f77b4" for f in sig["fdr_bh"]]

    ax.axvline(0, color="gray", linestyle="--", linewidth=1)
    for idx_i, (_, row) in enumerate(sig.iterrows()):
        y = y_pos[idx_i]
        col = colors[idx_i]
        ax.errorbar(
            row["beta_mr"], y,
            xerr=[[row["beta_mr"] - row["ci_low_b"]], [row["ci_high_b"] - row["beta_mr"]]],
            fmt="o", color=col, ecolor=col, elinewidth=1.6, capsize=3, markersize=6,
        )
        p_txt = f"P={row['pval_mr']:.2e}" if row["pval_mr"] < 1e-3 else f"P={row['pval_mr']:.4f}"
        if pd.notna(row["fdr_bh"]) and row["fdr_bh"] < 0.05:
            p_txt += f" (FDR={row['fdr_bh']:.4f})"
        ax.text(
            sig["ci_high_b"].max() + 0.04, y, p_txt,
            va="center", ha="left", fontsize=8.5, color=col, fontweight="bold" if col == "#d62728" else "normal"
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels(sig["label"], fontsize=9.5)
    ax.set_xlim(sig["ci_low_b"].min() - 0.05, sig["ci_high_b"].max() + 0.45)
    ax.set_xlabel("MR Effect Size (Beta per SD of Plasma Protein, 95% CI)", fontsize=10)
    ax.set_title("Significant Pan-Organ cis-MR Signals (Red = FDR < 0.05; Blue = Nominal P < 0.05)", fontsize=11, pad=10)
    sns.despine(ax=ax)
    plt.tight_layout()
    plt.savefig("results/figures/fig_key_targets_forest.pdf", bbox_inches="tight")
    plt.savefig("results/figures/fig_key_targets_forest.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Saved pan-organ heatmap and forest plot to results/figures/")


if __name__ == "__main__":
    main()

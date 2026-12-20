#!/usr/bin/env python3
"""
13_nature_style_figures.py
Publication-grade Nature / Kidney International style figures:
  1) fig1_study_design_and_mechanism.pdf/.png:
       Panel a: 4-stage multi-omics causal & single-nucleus workflow
       Panel b: Mechanistic & translational summary (TNFSF10-VLDL-uACR coupling,
                MMP7-doxycycline repurposing, FAP/ITGAV/SELENOP/NPPB subtypes,
                and exploratory kidney-brain links)
  2) Upgrades existing data figures with NPG palette, clean sans-serif typography,
     panel labels (a, b), and 300 DPI vector/raster export.
"""

import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import seaborn as sns

# Global Nature-style rcParams
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica"],
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "pdf.fonttype": 42,   # TrueType editable text in Illustrator
    "ps.fonttype": 42,
    "axes.linewidth": 0.8,
})

NPG_RED = "#E64B35"
NPG_BLUE = "#4DBBD5"
NPG_TEAL = "#00A087"
NPG_NAVY = "#3C5488"
NPG_ORANGE = "#F39B7F"
NPG_PURPLE = "#8491B4"


def draw_box(ax, x, y, w, h, title, body, fc="#F5F7FA", ec=NPG_NAVY, title_color=NPG_NAVY):
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.015,rounding_size=0.02",
        facecolor=fc, edgecolor=ec, linewidth=1.3
    )
    ax.add_patch(box)
    ax.text(x + w / 2, y + h - 0.038, title, ha="center", va="top",
            fontsize=9.2, fontweight="bold", color=title_color)
    ax.text(x + w / 2, y + h / 2 - 0.022, body, ha="center", va="center",
            fontsize=7.3, color="#222222", linespacing=1.32)


def draw_arrow(ax, x1, y1, x2, y2, color="#444444", style="-|>", lw=1.4, rad=0.0):
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle=style,
        mutation_scale=12,
        linewidth=lw,
        color=color,
        connectionstyle=f"arc3,rad={rad}",
    )
    ax.add_patch(arr)


def make_figure1():
    fig = plt.figure(figsize=(13.5, 7.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.15], wspace=0.14)

    # ---------------- Panel a: Study Workflow ----------------
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.axis("off")
    ax1.text(-0.02, 1.01, "a", fontsize=14, fontweight="bold", va="top", ha="left")
    ax1.text(0.05, 0.995, "Multi-Omics Genetic & Single-Nucleus Workflow", fontsize=11, fontweight="bold", va="top", color="#111111")

    draw_box(
        ax1, 0.05, 0.77, 0.90, 0.17,
        "1. Prospective Biobank Priors (Du et al., Nat Commun 2026)",
        "UK Biobank (N = 23,776): PANEL-adjusted Renal_Disease (|z| > 1.96)\n"
        "• 19 Plasma Proteins (Olink)   • 10 NMR Metabolites (Nightingale)",
        fc="#EEF4FA", ec=NPG_NAVY, title_color=NPG_NAVY
    )
    draw_arrow(ax1, 0.50, 0.77, 0.50, 0.71, color=NPG_NAVY)

    draw_box(
        ax1, 0.05, 0.49, 0.90, 0.21,
        "2. Bidirectional & Multi-SNP cis-MR Across 11 Renal + 5 Distal Traits",
        "• Exposure IVs: UKB-PPP ST9/ST16 (17/19 proteins, F ≥ 53.6) + OpenGWAS NMR (549 SNPs)\n"
        "• Renal Outcomes: CKDGen (eGFRcrea/cys, uACR, eGFR slope) & FinnGen R12 (7 subtypes)\n"
        "• Replication & QC: deCODE SomaScan, 100% Steiger, Reverse MR (530 eGFR / 57 uACR IVs)",
        fc="#F0FAF7", ec=NPG_TEAL, title_color=NPG_TEAL
    )
    draw_arrow(ax1, 0.50, 0.49, 0.50, 0.43, color=NPG_TEAL)

    draw_box(
        ax1, 0.05, 0.24, 0.90, 0.18,
        "3. Protein–Metabolite Coupling & KPMP Single-Nucleus Anchoring",
        "• Two-Step Mediation MR: Protein -> NMR Lipid -> Albuminuria (Sobel test)\n"
        "• KPMP Human Kidney snRNA-seq (172,847 nuclei; 29 donors: Ref, AKI, H-CKD, DKD)\n"
        "  Donor-level pseudobulk differential testing (avoiding pseudoreplication)",
        fc="#FFF6F2", ec=NPG_RED, title_color=NPG_RED
    )
    draw_arrow(ax1, 0.50, 0.24, 0.50, 0.18, color=NPG_RED)

    draw_box(
        ax1, 0.05, 0.02, 0.90, 0.15,
        "4. Pharmacological Directionality & Cross-Organ Extension",
        "• Open Targets v4: Concordant repurposing (MMP7 -> Doxycycline) vs. Safety alert (ITGAV)\n"
        "• Exploratory Kidney–Brain Axis: Bellenguez AD/Dementia & BIG40 Brain MRI (WMH)",
        fc="#F6F4FA", ec=NPG_PURPLE, title_color="#4E5B85"
    )

    # ---------------- Panel b: Mechanistic & Translational Model ----------------
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")
    ax2.text(-0.02, 1.01, "b", fontsize=14, fontweight="bold", va="top", ha="left")
    ax2.text(0.04, 0.995, "Causal Pathways, Single-Nucleus Anchors & Drug Repurposing", fontsize=11, fontweight="bold", va="top", color="#111111")

    # Section 1: Proteomic-Metabolomic Coupling (Top)
    sec1 = FancyBboxPatch((0.02, 0.58), 0.96, 0.36, boxstyle="round,pad=0.01,rounding_size=0.02",
                          facecolor="#F8FBFD", edgecolor="#B8D4E3", linewidth=1.0, linestyle="--")
    ax2.add_patch(sec1)
    ax2.text(0.04, 0.92, "Proteomic–Metabolomic Coupling Axis (Tier 1 FDR < 0.05)",
             fontsize=9.0, fontweight="bold", color=NPG_NAVY, va="top")

    draw_box(ax2, 0.04, 0.64, 0.22, 0.16, "TNFSF10 (TRAIL)", "AKI ↑ (P=0.020)\nuACR β=-0.042\n(FDR=0.0066)", fc="#E8F4FA", ec=NPG_NAVY)
    draw_box(ax2, 0.37, 0.64, 0.26, 0.16, "VLDL.L / VLDL.size", "Tier 1 Unidirectional\n(Reverse P ≥ 0.05)\n14.9% / 12.7% mediated", fc="#FFF5E6", ec="#D97B00", title_color="#B35900")
    draw_box(ax2, 0.74, 0.64, 0.22, 0.16, "Albuminuria (uACR)", "Glomerular Barrier\nTotal.FA 11.7% med.\n(Feedback lipids ↔)", fc="#FDECE8", ec=NPG_RED, title_color=NPG_RED)

    draw_arrow(ax2, 0.275, 0.72, 0.355, 0.72, color=NPG_NAVY, style="-[")
    ax2.text(0.315, 0.835, "Suppresses\nP=7.6e-8", ha="center", va="bottom", fontsize=7.2, color=NPG_NAVY, fontweight="bold")
    draw_arrow(ax2, 0.645, 0.72, 0.725, 0.72, color=NPG_RED, style="-|>")
    ax2.text(0.685, 0.835, "Increases\nFDR=3.3e-5", ha="center", va="bottom", fontsize=7.2, color=NPG_RED, fontweight="bold")

    # Section 2: Subtype Drivers & Drug Repurposing (Middle)
    sec2 = FancyBboxPatch((0.02, 0.23), 0.96, 0.32, boxstyle="round,pad=0.01,rounding_size=0.02",
                          facecolor="#F9FCFA", edgecolor="#B8DFD0", linewidth=1.0, linestyle="--")
    ax2.add_patch(sec2)
    ax2.text(0.04, 0.53, "Subtype-Resolved Causal Drivers & Pharmacological Directionality",
             fontsize=9.0, fontweight="bold", color=NPG_TEAL, va="top")

    draw_box(ax2, 0.05, 0.36, 0.27, 0.12, "Doxycycline (Approved)", "MMP7 Inhibitor\nDirection-Concordant", fc="#E6F5F0", ec=NPG_TEAL, title_color=NPG_TEAL)
    draw_box(ax2, 0.38, 0.36, 0.24, 0.12, "MMP7", "deCODE + FinnGen\nTransplant OR=1.37", fc="#FDECE8", ec=NPG_RED, title_color=NPG_RED)
    draw_box(ax2, 0.68, 0.36, 0.27, 0.12, "Kidney Transplant / ESKD", "WFIKKN1 OR=0.76\nSELENOP OR=0.44", fc="#F5F7FA", ec=NPG_NAVY)

    draw_arrow(ax2, 0.32, 0.42, 0.38, 0.42, color=NPG_TEAL, style="-[")
    draw_arrow(ax2, 0.62, 0.42, 0.68, 0.42, color=NPG_RED, style="-|>")

    ax2.text(0.50, 0.28,
             "• Filtration: FAP -> eGFRcrea (ST16 P=5.0e-6)   |   • DKD: NPPB OR=0.78 (deCODE + ST16) & HRC (DKD ↑ P=0.0097)\n"
             "• Safety Alert: ITGAV reduces uACR (FDR=0.0054) & ↓ in H-CKD (P=0.048) -> ITGAV blocker STX-100 discordant",
             ha="center", va="center", fontsize=7.8, color="#222222", linespacing=1.4)

    # Section 3: Exploratory Kidney-Brain Extension (Bottom)
    sec3 = FancyBboxPatch((0.02, 0.02), 0.96, 0.18, boxstyle="round,pad=0.01,rounding_size=0.02",
                          facecolor="#FAF8FC", edgecolor="#D3CCE3", linewidth=1.0, linestyle=":")
    ax2.add_patch(sec3)
    ax2.text(0.04, 0.18, "Exploratory Kidney–Brain Extension (Nominal P < 0.05; Hypothesis-Generating)",
             fontsize=8.8, fontweight="bold", color="#4E5B85", va="top")
    ax2.text(0.50, 0.085,
             "ITGAM (↑ in AKI, P=0.025) ──► AD / Dementia (OR=1.16, P=0.0058; ST16 P=0.077)\n"
             "ITGAV (↓ uACR, FDR=0.0054) ──┤ Brain WMH Volume (β=-0.127, P=0.021; SKAP1 β=-0.431, P=0.0028)",
             ha="center", va="center", fontsize=8.0, color="#333333", linespacing=1.45)

    plt.savefig("results/figures/fig1_study_design_and_mechanism.pdf", bbox_inches="tight")
    plt.savefig("results/figures/fig1_study_design_and_mechanism.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Generated Nature-style Figure 1 -> results/figures/fig1_study_design_and_mechanism.pdf/.png")


def upgrade_nmr_mediation_figure():
    fwd = pd.read_csv("results/tables/nmr_10metabolites_forward_mr.csv")
    rev = pd.read_csv("results/tables/nmr_10metabolites_reverse_mr.csv")
    med = pd.read_csv("results/tables/two_step_mediation_protein_nmr_results.csv")

    fwd_u = fwd[fwd["outcome"] == "CKDGen_uACR"][["metabolite", "beta_ivw_re", "se_ivw_re", "pval_ivw_re", "fdr_ivw"]].copy()
    rev_u = rev[rev["reverse_exposure"] == "CKDGen_uACR"][["metabolite", "rev_beta_ivw", "rev_se_ivw", "rev_pval_ivw"]].copy()
    merged = fwd_u.merge(rev_u, on="metabolite", how="inner").sort_values("pval_ivw_re", ascending=True)

    sns.set_style("ticks")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), gridspec_kw={"width_ratios": [1.35, 1.0]})

    y = np.arange(len(merged))[::-1]
    offset = 0.16
    ax1.axvline(0, color="#888888", linestyle="--", linewidth=0.9)
    ax1.errorbar(
        merged["beta_ivw_re"], y + offset, xerr=1.96 * merged["se_ivw_re"],
        fmt="o", color=NPG_RED, ecolor=NPG_RED, elinewidth=1.5, capsize=2.8, markersize=5.5,
        label="Forward MR (Metabolite → uACR)"
    )
    ax1.errorbar(
        merged["rev_beta_ivw"], y - offset, xerr=1.96 * merged["rev_se_ivw"],
        fmt="s", color=NPG_NAVY, ecolor=NPG_NAVY, elinewidth=1.5, capsize=2.8, markersize=5.0,
        label="Reverse MR (uACR → Metabolite)"
    )

    for yi, (_, row) in zip(y, merged.iterrows()):
        tag = ""
        if row["fdr_ivw"] < 0.05 and row["rev_pval_ivw"] >= 0.05:
            tag = "Tier 1 Causal"
            col = NPG_RED
        elif row["fdr_ivw"] < 0.05 and row["rev_pval_ivw"] < 0.05:
            tag = "Feedback"
            col = "#555555"
        else:
            col = "#555555"
        if tag:
            xpos = max(row["beta_ivw_re"] + 1.96 * row["se_ivw_re"], row["rev_beta_ivw"] + 1.96 * row["rev_se_ivw"]) + 0.025
            ax1.text(xpos, yi, tag, va="center", ha="left", fontsize=8.0, color=col, fontweight="bold" if "Tier 1" in tag else "normal")

    ax1.set_yticks(y)
    ax1.set_yticklabels(merged["metabolite"], fontweight="bold")
    ax1.set_xlim(-0.22, 0.85)
    ax1.set_xlabel("IVW Effect Size (Beta, 95% CI)")
    ax1.set_title("Bidirectional MR: NMR Metabolites & Albuminuria (uACR)", pad=10, fontweight="bold")
    ax1.text(-0.15, 1.06, "a", transform=ax1.transAxes, fontsize=13, fontweight="bold", va="top")
    ax1.legend(loc="lower right", frameon=True, edgecolor="#CCCCCC")
    sns.despine(ax=ax1)

    tnf = med[(med["protein"] == "TNFSF10") & (med["outcome"] == "CKDGen_uACR")].sort_values("mediation_pct", ascending=True)
    y2 = np.arange(len(tnf))
    bars = ax2.barh(y2, tnf["mediation_pct"], color=NPG_TEAL, alpha=0.88, edgecolor="#222222", linewidth=0.6, height=0.52)
    for bi, (_, r) in zip(bars, tnf.iterrows()):
        ax2.text(
            r["mediation_pct"] + 0.6, bi.get_y() + bi.get_height() / 2,
            f"{r['mediation_pct']:.1f}% (P={r['pval_mediation']:.3g})",
            va="center", ha="left", fontsize=8.3, fontweight="bold", color="#222222"
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(tnf["mediator_metabolite"], fontweight="bold")
    ax2.set_xlim(0, max(tnf["mediation_pct"]) + 9.5)
    ax2.set_xlabel("Proportion of TNFSF10 → uACR Effect Mediated (%)")
    ax2.set_title("Two-Step MR Mediation via NMR Traits", pad=10, fontweight="bold")
    ax2.text(-0.15, 1.06, "b", transform=ax2.transAxes, fontsize=13, fontweight="bold", va="top")
    sns.despine(ax=ax2)

    plt.tight_layout()
    plt.savefig("results/figures/fig_nmr_bidirectional_and_mediation.pdf", bbox_inches="tight")
    plt.savefig("results/figures/fig_nmr_bidirectional_and_mediation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Upgraded Nature-style NMR & Mediation figure.")


def main():
    os.makedirs("results/figures", exist_ok=True)
    make_figure1()
    upgrade_nmr_mediation_figure()


if __name__ == "__main__":
    main()

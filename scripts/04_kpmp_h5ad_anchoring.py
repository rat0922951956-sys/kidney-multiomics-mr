#!/usr/bin/env python3
"""
04_kpmp_h5ad_anchoring.py
Anchor Du et al. (2026) renal PANEL proteins & MR causal targets into the
KPMP Human Kidney Single-Nucleus RNA-seq Atlas (Lake et al., Nature 2023; 172,847 nuclei).

Performs:
  1) Memory-efficient CSR column slicing of target genes from .h5ad via h5py
  2) Exact 3-key alignment with KPMP_snRNA_S1_mapping.csv (Ref / AKI / H-CKD / DKD)
  3) Cell-type specificity profiling across 16 major renal lineages (subclass.l1)
     and injured proximal tubule state (subclass.l2: aPT vs PT)
  4) Donor-level pseudobulk differential analysis (avoiding single-cell pseudoreplication)
  5) Publication-grade DotPlot and disease-gradient heatmap outputs

Usage:
  python scripts/04_kpmp_h5ad_anchoring.py
"""

import argparse
import os
import h5py
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu


def read_h5_col(grp, col):
    obj = grp[col]
    if isinstance(obj, h5py.Group) and "categories" in obj and "codes" in obj:
        cats = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in obj["categories"][:]]
        codes = obj["codes"][:]
        return pd.Categorical.from_codes(codes, categories=cats)
    raw = obj[:]
    if raw.dtype.kind in ("S", "O"):
        return np.array([x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in raw])
    return raw


def extract_csr_columns(x_grp, n_obs, col_indices):
    """Extract specific gene columns from an H5AD CSR matrix X without loading full matrix."""
    indptr = x_grp["indptr"][:]
    indices = x_grp["indices"][:]
    data = x_grp["data"][:]

    col_map = {g_idx: pos for pos, g_idx in enumerate(col_indices)}
    out = np.zeros((n_obs, len(col_indices)), dtype=np.float32)

    target_set = set(col_indices)
    for row in range(n_obs):
        start, end = indptr[row], indptr[row + 1]
        row_cols = indices[start:end]
        row_vals = data[start:end]
        mask = np.isin(row_cols, list(target_set))
        if np.any(mask):
            for c_idx, val in zip(row_cols[mask], row_vals[mask]):
                out[row, col_map[int(c_idx)]] = val
    return out


def main():
    parser = argparse.ArgumentParser(description="KPMP H5AD single-nucleus anchoring for renal targets.")
    parser.add_argument(
        "--h5ad",
        default="data/raw/KPMP_scRNA/5dc03d39-ac5f-49e1-8630-a64d2e6e293b.h5ad",
        help="Path to KPMP H5AD file.",
    )
    parser.add_argument(
        "--mapping",
        default="data/raw/KPMP_scRNA/KPMP_snRNA_S1_mapping.csv",
        help="Path to KPMP S1 donor/condition mapping CSV.",
    )
    parser.add_argument(
        "--genes",
        default="FAP,ITGAV,TNFSF10,MMP7,SELENOP,NPPB,WFIKKN1,HAVCR1,ITGAM,HRC,PTPRF,ITGA11,MEP1B,CKB,CDA,ADGRE2,SKAP1,TSHB",
        help="Comma-separated gene symbols to anchor.",
    )
    parser.add_argument("--out_dir", default="results", help="Output base directory.")
    args = parser.parse_args()

    os.makedirs(os.path.join(args.out_dir, "tables"), exist_ok=True)
    os.makedirs(os.path.join(args.out_dir, "figures"), exist_ok=True)

    req_genes = [g.strip() for g in args.genes.split(",") if g.strip()]

    with h5py.File(args.h5ad, "r") as f:
        feature_names = list(read_h5_col(f["var"], "feature_name"))
        gene_to_idx = {g: i for i, g in enumerate(feature_names)}
        found_genes = [g for g in req_genes if g in gene_to_idx]
        missing_genes = [g for g in req_genes if g not in gene_to_idx]
        if missing_genes:
            print(f"Note: genes not in H5AD var: {missing_genes}")

        obs_df = pd.DataFrame({
            "donor_id": pd.Series(read_h5_col(f["obs"], "donor_id")).astype(str),
            "experiment_id": pd.Series(read_h5_col(f["obs"], "experiment_id")).astype(str),
            "specimen": pd.Series(read_h5_col(f["obs"], "specimen")).astype(str),
            "subclass_l1": pd.Series(read_h5_col(f["obs"], "subclass.l1")).astype(str),
            "subclass_l2": pd.Series(read_h5_col(f["obs"], "subclass.l2")).astype(str),
        })

        n_obs = len(obs_df)
        col_indices = [gene_to_idx[g] for g in found_genes]
        print(f"Extracting {len(found_genes)} genes across {n_obs:,} nuclei from CSR matrix...")
        expr_mat = extract_csr_columns(f["X"], n_obs, col_indices)

    # Align with S1 condition mapping
    s1 = pd.read_csv(args.mapping)
    # Harmonize column names flexibly
    s1_cols = {c.lower(): c for c in s1.columns}
    exp_col = s1_cols.get("experiment_id") or s1_cols.get("experiment")
    spec_col = s1_cols.get("specimen")
    don_col = s1_cols.get("donor_id") or s1_cols.get("patient")
    cond_col = s1_cols.get("s1_condition_level2") or s1_cols.get("condition_level2")

    s1_sub = s1[[exp_col, spec_col, don_col, cond_col]].copy()
    s1_sub.columns = ["experiment_id", "specimen", "donor_id", "condition"]
    for c in ["experiment_id", "specimen", "donor_id"]:
        s1_sub[c] = s1_sub[c].astype(str)
    s1_sub = s1_sub.drop_duplicates(subset=["experiment_id", "specimen", "donor_id"])

    obs_df = obs_df.merge(s1_sub, on=["experiment_id", "specimen", "donor_id"], how="left")
    print("Condition counts (nuclei):", obs_df["condition"].value_counts(dropna=False).to_dict())

    expr_df = pd.DataFrame(expr_mat, columns=found_genes)
    full_df = pd.concat([obs_df, expr_df], axis=1)

    # 1. Cell-type l1 summary (pct_expressed & mean_expr)
    ct_records = []
    for ct, grp in full_df.groupby("subclass_l1"):
        for g in found_genes:
            vals = grp[g].values
            ct_records.append({
                "subclass_l1": ct,
                "n_nuclei": len(grp),
                "gene_symbol": g,
                "pct_expressed": float(np.mean(vals > 0) * 100.0),
                "mean_expr": float(np.mean(vals)),
            })
    ct_df = pd.DataFrame(ct_records)
    ct_out = os.path.join(args.out_dir, "tables", "kpmp_celltype_l1_expression.csv")
    ct_df.to_csv(ct_out, index=False, encoding="utf-8-sig")

    # 2. Donor-level pseudobulk across Ref / AKI / H-CKD / DKD
    pb = full_df.groupby(["donor_id", "condition"], dropna=True)[found_genes].mean().reset_index()
    pb_records = []
    for cond in ["AKI", "H-CKD", "DKD"]:
        ref_vals_all = pb[pb["condition"] == "Ref"]
        case_vals_all = pb[pb["condition"] == cond]
        for g in found_genes:
            v_ref = ref_vals_all[g].values
            v_case = case_vals_all[g].values
            if len(np.unique(np.concatenate([v_case, v_ref]))) <= 1:
                pval = 1.0
            else:
                _, pval = mannwhitneyu(v_case, v_ref, alternative="two-sided")
            m_ref = float(np.mean(v_ref))
            m_case = float(np.mean(v_case))
            log2fc = float(np.log2((m_case + 1e-4) / (m_ref + 1e-4)))
            pb_records.append({
                "gene_symbol": g,
                "comparison": f"{cond}_vs_Ref",
                "n_donors_case": len(v_case),
                "n_donors_ref": len(v_ref),
                "mean_ref": m_ref,
                "mean_case": m_case,
                "log2FC": log2fc,
                "pval_mwu": float(pval),
            })
    pb_df = pd.DataFrame(pb_records).sort_values("pval_mwu")
    pb_out = os.path.join(args.out_dir, "tables", "kpmp_pseudobulk_disease_stats.csv")
    pb_df.to_csv(pb_out, index=False, encoding="utf-8-sig")

    # 3. Injured PT (aPT) vs healthy PT summary
    pt_sub = full_df[full_df["subclass_l2"].isin(["PT-S1", "PT-S2", "PT-S3", "aPT", "dPT"])]
    pt_summary = pt_sub.groupby("subclass_l2")[found_genes].mean().T
    pt_summary.to_csv(os.path.join(args.out_dir, "tables", "kpmp_pt_substates_mean_expr.csv"), encoding="utf-8-sig")

    # 4. Plot 1: Cell-type DotPlot
    sns.set_style("whitegrid")
    piv_mean = ct_df.pivot(index="gene_symbol", columns="subclass_l1", values="mean_expr").loc[found_genes]
    piv_pct = ct_df.pivot(index="gene_symbol", columns="subclass_l1", values="pct_expressed").loc[found_genes]
    # Row-wise z-score for color clarity
    piv_z = piv_mean.sub(piv_mean.mean(axis=1), axis=0).div(piv_mean.std(axis=1).replace(0, 1), axis=0)

    fig, ax = plt.subplots(figsize=(12, 7.5))
    x_cats = list(piv_mean.columns)
    y_cats = list(piv_mean.index)[::-1]
    xs, ys, sizes, colors = [], [], [], []
    for yi, g in enumerate(y_cats):
        for xi, ct in enumerate(x_cats):
            xs.append(xi)
            ys.append(yi)
            sizes.append(max(piv_pct.loc[g, ct] * 3.5, 4.0))
            colors.append(piv_z.loc[g, ct])

    sc = ax.scatter(xs, ys, s=sizes, c=colors, cmap="RdBu_r", vmin=-2.0, vmax=2.5, edgecolors="black", linewidths=0.4)
    ax.set_xticks(range(len(x_cats)))
    ax.set_xticklabels(x_cats, rotation=45, ha="right", fontsize=10)
    ax.set_yticks(range(len(y_cats)))
    ax.set_yticklabels(y_cats, fontsize=10, fontweight="bold")
    ax.set_title("KPMP Human Kidney snRNA-seq (172,847 Nuclei): Cell-Type Anchoring of Renal Targets", fontsize=12, pad=12)
    cbar = plt.colorbar(sc, ax=ax, shrink=0.65, pad=0.02)
    cbar.set_label("Row Z-score (Mean Expression)", fontsize=9)
    # Size legend
    for pct_val in [10, 30, 60]:
        ax.scatter([], [], s=pct_val * 3.5, c="gray", alpha=0.6, edgecolors="black", label=f"{pct_val}% expressed")
    ax.legend(title="% Nuclei Expressing", loc="upper left", bbox_to_anchor=(1.02, 0.35), frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "figures", "fig_kpmp_celltype_dotplot.pdf"), bbox_inches="tight")
    plt.savefig(os.path.join(args.out_dir, "figures", "fig_kpmp_celltype_dotplot.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 5. Plot 2: Donor-level Pseudobulk Disease Gradient Heatmap (Ref -> AKI -> H-CKD -> DKD)
    cond_order = [c for c in ["Ref", "AKI", "H-CKD", "DKD"] if c in pb["condition"].values]
    pb_mean = pb.groupby("condition")[found_genes].mean().loc[cond_order].T
    pb_z = pb_mean.sub(pb_mean.mean(axis=1), axis=0).div(pb_mean.std(axis=1).replace(0, 1), axis=0)

    fig, ax = plt.subplots(figsize=(6.5, 7.5))
    sns.heatmap(pb_z, cmap="coolwarm", center=0, annot=pb_mean.round(3), fmt=".3f",
                linewidths=0.5, cbar_kws={"label": "Donor Pseudobulk Z-score"}, ax=ax)
    ax.set_title("Donor-Level Expression Across Kidney Disease States (n=29 Donors)", fontsize=11, pad=10)
    ax.set_xlabel("Condition (KPMP S1)", fontsize=10)
    ax.set_ylabel("Gene Symbol", fontsize=10)
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "figures", "fig_kpmp_disease_gradient_heatmap.pdf"), bbox_inches="tight")
    plt.savefig(os.path.join(args.out_dir, "figures", "fig_kpmp_disease_gradient_heatmap.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Top donor-level pseudobulk differences (pval_mwu < 0.10):")
    print(pb_df[pb_df["pval_mwu"] < 0.10].to_string(index=False))
    print("\nSaved KPMP tables & figures successfully.")


if __name__ == "__main__":
    main()

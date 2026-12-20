#!/usr/bin/env python3
"""
12_ukbppp_st16_multisnp_sensitivity.py
Multi-SNP conditional cis-MR sensitivity analysis using UKB-PPP ST16
conditionally independent cis-pQTLs (Beta(cond), SE(cond)) for core renal/brain targets.
Provides IVW-RE, Weighted Median, Cochran's Q, and MR-Egger intercept tests.
"""

import gzip
import math
import os
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2


def ivw_re(bx, by, sy):
    w = 1.0 / (sy ** 2)
    b_ivw = np.sum(w * bx * by) / np.sum(w * (bx ** 2))
    q_stat = np.sum(w * ((by - b_ivw * bx) ** 2))
    df = max(len(bx) - 1, 1)
    q_pval = float(chi2.sf(q_stat, df)) if len(bx) > 1 else np.nan
    sigma2 = max(q_stat / df, 1.0) if len(bx) > 1 else 1.0
    se_ivw = math.sqrt(sigma2 / np.sum(w * (bx ** 2)))
    p_ivw = float(2 * norm.sf(abs(b_ivw / se_ivw)))
    return float(b_ivw), float(se_ivw), p_ivw, float(q_pval)


def weighted_median(bx, by, sy):
    if len(bx) < 3:
        return np.nan, np.nan
    ratios = by / bx
    weights = (bx ** 2) / (sy ** 2)
    weights = weights / np.sum(weights)
    order = np.argsort(ratios)
    cw = np.cumsum(weights[order]) - 0.5 * weights[order]
    med = float(np.interp(0.5, cw, ratios[order]))
    rng = np.random.default_rng(42)
    boots = []
    n = len(bx)
    for _ in range(400):
        idx = rng.integers(0, n, n)
        rr, ww = ratios[idx], weights[idx]
        ww = ww / np.sum(ww)
        oo = np.argsort(rr)
        cwb = np.cumsum(ww[oo]) - 0.5 * ww[oo]
        boots.append(np.interp(0.5, cwb, rr[oo]))
    se_wm = float(np.std(boots, ddof=1))
    p_wm = float(2 * norm.sf(abs(med / se_wm))) if se_wm > 0 else np.nan
    return med, p_wm


def egger_intercept(bx, by, sy):
    if len(bx) < 3:
        return np.nan
    sign = np.where(bx < 0, -1.0, 1.0)
    bx_o, by_o = bx * sign, by * sign
    w = 1.0 / (sy ** 2)
    X = np.column_stack([np.ones_like(bx_o), bx_o])
    try:
        XtWX = X.T @ (w[:, None] * X)
        coef = np.linalg.solve(XtWX, X.T @ (w * by_o))
        resid = by_o - X @ coef
        sigma2 = max(np.sum(w * (resid ** 2)) / (len(bx_o) - 2), 1.0)
        cov = sigma2 * np.linalg.inv(XtWX)
        se_int = math.sqrt(cov[0, 0])
        return float(2 * norm.sf(abs(coef[0] / se_int)))
    except np.linalg.LinAlgError:
        return np.nan


def find_col(header, cands):
    hl = {c.lower(): i for i, c in enumerate(header)}
    for c in cands:
        if c.lower() in hl:
            return hl[c.lower()]
    return None


def scan_outcome(path, sep, cols, target_rsids, target_hg37=None, neg_log10=False):
    hits_rs, hits_cp = {}, {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split(sep)
        rs_i = find_col(header, cols["rsid"])
        c_i = find_col(header, cols["chr"])
        p_i = find_col(header, cols["pos"])
        ea_i = find_col(header, cols["ea"])
        oa_i = find_col(header, cols["oa"])
        b_i = find_col(header, cols["beta"])
        s_i = find_col(header, cols["se"])
        for line in f:
            parts = line.rstrip("\r\n").split(sep)
            rs = parts[rs_i] if rs_i is not None and rs_i < len(parts) else ""
            ch = parts[c_i].lstrip("0").replace("chr", "") if c_i is not None and c_i < len(parts) else ""
            po = parts[p_i] if p_i is not None and p_i < len(parts) else ""
            in_rs = rs in target_rsids
            in_cp = (target_hg37 is not None) and ((ch, po) in target_hg37)
            if in_rs or in_cp:
                try:
                    rec = {"ea": parts[ea_i].upper(), "oa": parts[oa_i].upper(), "beta": float(parts[b_i]), "se": float(parts[s_i])}
                    if in_rs:
                        hits_rs[rs] = rec
                    if in_cp:
                        hits_cp[(ch, po)] = rec
                except (ValueError, IndexError):
                    continue
    return hits_rs, hits_cp


def main():
    core_genes = {"FAP", "ITGAV", "TNFSF10", "MMP7", "SELENOP", "NPPB", "WFIKKN1", "ITGAM", "HAVCR1"}
    st16 = pd.read_csv("data/raw/_extracts/Sun2023_ST16_conditional_cis.tsv", sep="\t")
    st16["gene_symbol"] = st16["UKBPPP ProteinID"].astype(str).str.split(":").str[0]
    st16 = st16[st16["gene_symbol"].isin(core_genes) & (st16["Cis/trans"] == "cis")].copy()

    vp = st16["Variant ID"].astype(str).str.split(":", expand=True)
    st16["chr"] = vp[0].str.replace("chr", "")
    st16["pos_hg37"] = vp[1]
    st16["oa"] = vp[2].str.upper()
    st16["ea"] = vp[3].str.upper()
    st16["beta"] = pd.to_numeric(st16["Beta(cond)"], errors="coerce")
    st16["se"] = pd.to_numeric(st16["SE(cond)"], errors="coerce")
    st16["f_stat"] = (st16["beta"] / st16["se"]) ** 2
    st16 = st16[(st16["f_stat"] > 10) & st16["rsID"].astype(str).str.startswith("rs")].copy()

    print("Conditional cis-pQTL counts per core protein (ST16, F > 10):")
    print(st16.groupby("gene_symbol")["rsID"].nunique().to_string())

    target_rsids = set(st16["rsID"].astype(str))
    target_hg37 = set(zip(st16["chr"].astype(str), st16["pos_hg37"].astype(str)))

    outcomes = [
        ("CKDGen_eGFRcrea", "data/raw/CKDGen/Stanzick2021/metal_eGFR_meta1.TBL.map.annot.gc.gz", "\t", True,
         {"rsid": ["RSID"], "chr": ["chr"], "pos": ["pos"], "ea": ["Allele1"], "oa": ["Allele2"], "beta": ["Effect"], "se": ["StdErr"]}),
        ("CKDGen_uACR", "data/raw/CKDGen/Teumer2019/formatted_20170711-UACR_overall-ALL-nstud_27-sumMac_400.tbl.rsid.gz", " ", True,
         {"rsid": ["RSID"], "chr": ["Chr"], "pos": ["Pos_b37"], "ea": ["Allele1"], "oa": ["Allele2"], "beta": ["Effect"], "se": ["StdErr"]}),
        ("FinnGen_Transplant", "data/raw/FinnGen_R12/finngen_R12_Z21_KIDNEY_TRANSPLANT_STATUS.gz", "\t", False,
         {"rsid": ["rsids"], "chr": ["#chrom"], "pos": ["pos"], "ea": ["alt"], "oa": ["ref"], "beta": ["beta"], "se": ["sebeta"]}),
        ("FinnGen_DKD", "data/raw/FinnGen_R12/finngen_R12_DM_NEPHROPATHY.gz", "\t", False,
         {"rsid": ["rsids"], "chr": ["#chrom"], "pos": ["pos"], "ea": ["alt"], "oa": ["ref"], "beta": ["beta"], "se": ["sebeta"]}),
        ("Bellenguez_AD_Dementia", "data/raw/SubprojectB_GWAS/Bellenguez2022_AD/GCST90027158_buildGRCh38.tsv.gz", "\t", False,
         {"rsid": ["variant_id"], "chr": ["chromosome"], "pos": ["base_pair_location"], "ea": ["effect_allele"], "oa": ["other_allele"], "beta": ["beta"], "se": ["standard_error"]}),
        ("BIG40_WMH_Volume", "data/raw/SubprojectB_GWAS/BIG40_BrainMRI/1437.txt.gz", " ", True,
         {"rsid": ["rsid"], "chr": ["chr"], "pos": ["pos"], "ea": ["a2"], "oa": ["a1"], "beta": ["beta"], "se": ["se"]}),
    ]

    rows = []
    for out_name, path, sep, use_hg37, cmap in outcomes:
        print(f"Scanning {out_name} ...", flush=True)
        hits_rs, hits_cp = scan_outcome(path, sep, cmap, target_rsids, target_hg37 if use_hg37 else None)
        for gene, grp in st16.groupby("gene_symbol"):
            bx_l, by_l, sy_l = [], [], []
            for _, r in grp.iterrows():
                rs = str(r["rsID"])
                cp = (str(r["chr"]), str(r["pos_hg37"]))
                h = hits_rs.get(rs) or (hits_cp.get(cp) if use_hg37 else None)
                if not h:
                    continue
                if r["ea"] == h["ea"] and r["oa"] == h["oa"]:
                    sign = 1.0
                elif r["ea"] == h["oa"] and r["oa"] == h["ea"]:
                    sign = -1.0
                else:
                    continue
                bx_l.append(float(r["beta"]))
                by_l.append(float(h["beta"]) * sign)
                sy_l.append(float(h["se"]))
            if len(bx_l) == 0:
                continue
            bx, by, sy = map(np.array, (bx_l, by_l, sy_l))
            b_ivw, se_ivw, p_ivw, q_pval = ivw_re(bx, by, sy)
            med, p_wm = weighted_median(bx, by, sy)
            p_int = egger_intercept(bx, by, sy)
            rows.append({
                "protein": gene,
                "outcome": out_name,
                "n_cond_snps": len(bx),
                "beta_ivw_re": b_ivw,
                "se_ivw_re": se_ivw,
                "pval_ivw_re": p_ivw,
                "q_het_pval": q_pval,
                "beta_wm": med,
                "pval_wm": p_wm,
                "egger_intercept_pval": p_int,
            })

    res_df = pd.DataFrame(rows).sort_values("pval_ivw_re")
    out_path = "results/tables/ukbppp_st16_multisnp_sensitivity_mr.csv"
    res_df.to_csv(out_path, index=False, encoding="utf-8-sig")
    print(f"\nSaved {len(res_df)} multi-SNP sensitivity results -> {out_path}")
    print("\nMulti-SNP Sensitivity Hits (pval_ivw_re < 0.05):")
    print(res_df[res_df["pval_ivw_re"] < 0.05].to_string(index=False))


if __name__ == "__main__":
    main()

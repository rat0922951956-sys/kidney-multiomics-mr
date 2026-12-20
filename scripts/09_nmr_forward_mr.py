#!/usr/bin/env python3
"""
09_nmr_forward_mr.py
Multi-SNP Forward MR (Random-Effects IVW, Weighted Median, MR-Egger intercept,
Cochran's Q heterogeneity, BH-FDR) for the 10 Renal PANEL NMR metabolites
against 8 core kidney & brain endpoints.
"""

import gzip
import math
import os
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2


def calc_bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    fdr = np.minimum.accumulate((pvals[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty_like(fdr)
    out[order] = np.minimum(fdr, 1.0)
    return out


def ivw_re(bx, sx, by, sy):
    """Multiplicative random-effects IVW + Cochran's Q."""
    w = 1.0 / (sy ** 2)
    b_ivw = np.sum(w * bx * by) / np.sum(w * (bx ** 2))
    q_stat = np.sum(w * ((by - b_ivw * bx) ** 2))
    df = max(len(bx) - 1, 1)
    q_pval = float(chi2.sf(q_stat, df)) if len(bx) > 1 else np.nan
    # Multiplicative random-effects SE (if Q > df, inflate variance by Q/df)
    sigma2 = max(q_stat / df, 1.0) if len(bx) > 1 else 1.0
    se_ivw = math.sqrt(sigma2 / np.sum(w * (bx ** 2)))
    p_ivw = float(2 * norm.sf(abs(b_ivw / se_ivw)))
    return float(b_ivw), float(se_ivw), p_ivw, float(q_pval)


def weighted_median_mr(bx, by, sy):
    """Weighted median estimator with bootstrap SE (500 reps)."""
    ratios = by / bx
    weights = (bx ** 2) / (sy ** 2)
    weights = weights / np.sum(weights)
    order = np.argsort(ratios)
    r_s = ratios[order]
    w_s = weights[order]
    cum_w = np.cumsum(w_s) - 0.5 * w_s
    med = float(np.interp(0.5, cum_w, r_s))

    rng = np.random.default_rng(42)
    boots = []
    n = len(bx)
    for _ in range(400):
        idx = rng.integers(0, n, n)
        rr = ratios[idx]
        ww = weights[idx]
        ww = ww / np.sum(ww)
        oo = np.argsort(rr)
        cw = np.cumsum(ww[oo]) - 0.5 * ww[oo]
        boots.append(np.interp(0.5, cw, rr[oo]))
    se_wm = float(np.std(boots, ddof=1))
    p_wm = float(2 * norm.sf(abs(med / se_wm))) if se_wm > 0 else np.nan
    return med, se_wm, p_wm


def egger_intercept_test(bx, by, sy):
    """MR-Egger weighted linear regression intercept test for horizontal pleiotropy."""
    if len(bx) < 3:
        return np.nan, np.nan
    # Orient all bx positive
    sign = np.where(bx < 0, -1.0, 1.0)
    bx_o = bx * sign
    by_o = by * sign
    w = 1.0 / (sy ** 2)
    X = np.column_stack([np.ones_like(bx_o), bx_o])
    XtWX = X.T @ (w[:, None] * X)
    XtWy = X.T @ (w * by_o)
    try:
        coef = np.linalg.solve(XtWX, XtWy)
        resid = by_o - X @ coef
        df = len(bx_o) - 2
        sigma2 = max(np.sum(w * (resid ** 2)) / df, 1.0)
        cov = sigma2 * np.linalg.inv(XtWX)
        intercept = float(coef[0])
        se_int = float(math.sqrt(cov[0, 0]))
        p_int = float(2 * norm.sf(abs(intercept / se_int)))
        return intercept, p_int
    except np.linalg.LinAlgError:
        return np.nan, np.nan


def find_col(header, candidates):
    h_low = {c.lower(): i for i, c in enumerate(header)}
    for cand in candidates:
        if cand.lower() in h_low:
            return h_low[cand.lower()]
    return None


def scan_outcome(path, sep, cols, target_rsids, target_hg37=None, neg_log10_p=False):
    hits_rs = {}
    hits_cp = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split(sep)
        rs_i = find_col(header, cols["rsid"])
        c_i = find_col(header, cols["chr"])
        p_i = find_col(header, cols["pos"])
        ea_i = find_col(header, cols["ea"])
        oa_i = find_col(header, cols["oa"])
        b_i = find_col(header, cols["beta"])
        s_i = find_col(header, cols["se"])
        pv_i = find_col(header, cols["pval"])

        for line in f:
            parts = line.rstrip("\r\n").split(sep)
            rs = parts[rs_i] if rs_i is not None and rs_i < len(parts) else ""
            ch = parts[c_i].lstrip("0").replace("chr", "") if c_i is not None and c_i < len(parts) else ""
            po = parts[p_i] if p_i is not None and p_i < len(parts) else ""
            in_rs = rs in target_rsids
            in_cp = (target_hg37 is not None) and ((ch, po) in target_hg37)
            if in_rs or in_cp:
                try:
                    pv = float(parts[pv_i])
                    if neg_log10_p:
                        pv = 10 ** (-pv)
                    rec = {
                        "ea": parts[ea_i].upper(),
                        "oa": parts[oa_i].upper(),
                        "beta": float(parts[b_i]),
                        "se": float(parts[s_i]),
                        "pval": pv,
                    }
                    if in_rs:
                        hits_rs[rs] = rec
                    if in_cp:
                        hits_cp[(ch, po)] = rec
                except (ValueError, IndexError):
                    continue
    return hits_rs, hits_cp


def main():
    ivs = pd.read_csv("data/processed/renal_panel_nmr_mqtl_ivs.csv")
    target_rsids = set(ivs["rsid"].dropna().astype(str))
    target_hg37 = set(zip(ivs["chr_str"].astype(str), ivs["pos"].dropna().astype(int).astype(str)))

    outcomes = [
        ("CKDGen_eGFRcrea", "data/raw/CKDGen/Stanzick2021/metal_eGFR_meta1.TBL.map.annot.gc.gz", "\t", True, False,
         {"rsid": ["RSID"], "chr": ["chr", "Chr"], "pos": ["pos", "Pos_b37"], "ea": ["Allele1"], "oa": ["Allele2"], "beta": ["Effect"], "se": ["StdErr"], "pval": ["P.value", "P-value"]}),
        ("CKDGen_eGFRcys", "data/raw/CKDGen/Stanzick2021/metal_eGFRcys_meta1.TBL.map.annot.gc.gz", "\t", True, False,
         {"rsid": ["RSID"], "chr": ["chr", "Chr"], "pos": ["pos", "Pos_b37"], "ea": ["Allele1"], "oa": ["Allele2"], "beta": ["Effect"], "se": ["StdErr"], "pval": ["P.value", "P-value"]}),
        ("CKDGen_uACR", "data/raw/CKDGen/Teumer2019/formatted_20170711-UACR_overall-ALL-nstud_27-sumMac_400.tbl.rsid.gz", " ", True, False,
         {"rsid": ["RSID"], "chr": ["Chr", "chr"], "pos": ["Pos_b37", "Pos"], "ea": ["Allele1"], "oa": ["Allele2"], "beta": ["Effect"], "se": ["StdErr"], "pval": ["P-value", "P.value"]}),
        ("CKDGen_eGFR_decline_adjDM", "data/raw/CKDGen/Gorski2022/CKDGen_eGFR-decline_overall_adjDM.txt.gz", "\t", True, False,
         {"rsid": ["RSID"], "chr": ["Chr", "chr"], "pos": ["Pos_b37", "Pos"], "ea": ["Allele1"], "oa": ["Allele2"], "beta": ["Effect"], "se": ["StdErr"], "pval": ["P-value", "P.value"]}),
        ("FinnGen_CKD", "data/raw/FinnGen_R12/finngen_R12_N14_CHRONKIDNEYDIS.gz", "\t", False, False,
         {"rsid": ["rsids"], "chr": ["#chrom"], "pos": ["pos"], "ea": ["alt"], "oa": ["ref"], "beta": ["beta"], "se": ["sebeta"], "pval": ["pval"]}),
        ("FinnGen_DKD", "data/raw/FinnGen_R12/finngen_R12_DM_NEPHROPATHY.gz", "\t", False, False,
         {"rsid": ["rsids"], "chr": ["#chrom"], "pos": ["pos"], "ea": ["alt"], "oa": ["ref"], "beta": ["beta"], "se": ["sebeta"], "pval": ["pval"]}),
        ("Bellenguez_AD_Dementia", "data/raw/SubprojectB_GWAS/Bellenguez2022_AD/GCST90027158_buildGRCh38.tsv.gz", "\t", False, False,
         {"rsid": ["variant_id"], "chr": ["chromosome"], "pos": ["base_pair_location"], "ea": ["effect_allele"], "oa": ["other_allele"], "beta": ["beta"], "se": ["standard_error"], "pval": ["p_value"]}),
        ("BIG40_WMH_Volume", "data/raw/SubprojectB_GWAS/BIG40_BrainMRI/1437.txt.gz", " ", True, True,
         {"rsid": ["rsid"], "chr": ["chr"], "pos": ["pos"], "ea": ["a2"], "oa": ["a1"], "beta": ["beta"], "se": ["se"], "pval": ["pval(-log10)"]}),
    ]

    results = []
    for out_name, path, sep, use_hg37, neg_log10, cmap in outcomes:
        print(f"Scanning {out_name} ...", flush=True)
        hits_rs, hits_cp = scan_outcome(path, sep, cmap, target_rsids, target_hg37 if use_hg37 else None, neg_log10)

        for feat, grp in ivs.groupby("du2026_feature"):
            bx_l, sx_l, by_l, sy_l = [], [], [], []
            for _, row in grp.iterrows():
                rs = str(row["rsid"])
                cp = (str(row["chr_str"]), str(int(row["pos"]))) if pd.notna(row["pos"]) else ("", "")
                h = hits_rs.get(rs) or (hits_cp.get(cp) if use_hg37 else None)
                if not h:
                    continue
                ea_e = str(row["ea"]).upper()
                oa_e = str(row["nea"]).upper()
                if ea_e == h["ea"] and oa_e == h["oa"]:
                    sign = 1.0
                elif ea_e == h["oa"] and oa_e == h["ea"]:
                    sign = -1.0
                else:
                    continue
                bx_l.append(float(row["beta"]))
                sx_l.append(float(row["se"]))
                by_l.append(float(h["beta"]) * sign)
                sy_l.append(float(h["se"]))

            if len(bx_l) < 3:
                continue
            bx, sx, by, sy = map(np.array, (bx_l, sx_l, by_l, sy_l))
            b_ivw, se_ivw, p_ivw, q_pval = ivw_re(bx, sx, by, sy)
            b_wm, se_wm, p_wm = weighted_median_mr(bx, by, sy)
            egger_int, p_int = egger_intercept_test(bx, by, sy)

            results.append({
                "metabolite": feat,
                "outcome": out_name,
                "n_snps": len(bx),
                "beta_ivw_re": b_ivw,
                "se_ivw_re": se_ivw,
                "pval_ivw_re": p_ivw,
                "beta_wm": b_wm,
                "pval_wm": p_wm,
                "q_het_pval": q_pval,
                "egger_intercept": egger_int,
                "egger_intercept_pval": p_int,
            })

    res_df = pd.DataFrame(results)
    if len(res_df) > 0:
        res_df["fdr_ivw"] = calc_bh_fdr(res_df["pval_ivw_re"].values)
        res_df = res_df.sort_values("pval_ivw_re")

    os.makedirs("results/tables", exist_ok=True)
    out_path = "results/tables/nmr_10metabolites_forward_mr.csv"
    res_df.to_csv(out_path, index=False, encoding="utf-8-sig")
    print(f"\nSaved {len(res_df)} NMR Forward MR results -> {out_path}")
    print("\nSignificant NMR MR hits (fdr_ivw < 0.05 or pval_ivw_re < 0.05):")
    print(res_df[res_df["pval_ivw_re"] < 0.05][["metabolite", "outcome", "n_snps", "beta_ivw_re", "pval_ivw_re", "fdr_ivw", "pval_wm", "egger_intercept_pval"]].to_string(index=False))


if __name__ == "__main__":
    main()

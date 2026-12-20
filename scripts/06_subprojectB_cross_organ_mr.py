#!/usr/bin/env python3
"""
06_subprojectB_cross_organ_mr.py
Subproject B (Kidney-Brain & Cardiorenal-Metabolic Axes):
Evaluate causal effects of the 17 renal PANEL proteins (UKB-PPP cis-pQTLs) on:
  1) Bellenguez 2022 Dementia / AD (GRCh38)
  2) HERMES 2020 Heart Failure (GRCh38)
  3) Oxford BIG40 Brain MRI (GRCh37; 1437 WMH volume, 0019 Left Hippocampus, 0020 Right Hippocampus)
     Note: In BIG40 stats33k, `a2` is the effect allele and `pval(-log10)` is -log10(P).
"""

import gzip
import math
import os
import numpy as np
import pandas as pd
from scipy.stats import norm


def calc_bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    fdr = np.minimum.accumulate((pvals[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty_like(fdr)
    out[order] = np.minimum(fdr, 1.0)
    return out


def scan_tsv_gz(path, target_rsids, target_pos, col_map, pos_build="38", neg_log10_p=False, sep="\t"):
    hits_rs = {}
    hits_cp = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split(sep)
        idx = {c: i for i, c in enumerate(header)}
        rs_i = idx[col_map["rsid"]]
        c_i = idx[col_map["chr"]]
        p_i = idx[col_map["pos"]]
        ea_i = idx[col_map["ea"]]
        oa_i = idx[col_map["oa"]]
        b_i = idx[col_map["beta"]]
        s_i = idx[col_map["se"]]
        pv_i = idx[col_map["pval"]]

        for line in f:
            parts = line.rstrip("\r\n").split(sep)
            rs = parts[rs_i]
            ch = parts[c_i].lstrip("0").replace("chr", "")
            po = parts[p_i]
            if (rs in target_rsids) or ((ch, po) in target_pos):
                try:
                    pval_raw = float(parts[pv_i])
                    pval = 10 ** (-pval_raw) if neg_log10_p else pval_raw
                    rec = {
                        "out_rsid": rs,
                        "out_ea": parts[ea_i].upper(),
                        "out_oa": parts[oa_i].upper(),
                        "out_beta": float(parts[b_i]),
                        "out_se": float(parts[s_i]),
                        "out_pval": pval,
                    }
                    if rs in target_rsids:
                        hits_rs[rs] = rec
                    if (ch, po) in target_pos:
                        hits_cp[(ch, po)] = rec
                except (ValueError, IndexError):
                    continue
    return hits_rs, hits_cp


def main():
    ivs = pd.read_csv("data/processed/renal_panel_ukbppp_cis_ivs.csv")
    target_rsids = set(ivs["SNP"].dropna().astype(str))
    target_hg38 = set(zip(ivs["chr"].astype(str), ivs["pos_hg38"].astype(int).astype(str)))
    target_hg37 = set(zip(ivs["chr"].astype(str), ivs["pos_hg37"].dropna().astype(int).astype(str)))

    specs = [
        {
            "name": "Bellenguez_AD_Dementia",
            "path": "data/raw/SubprojectB_GWAS/Bellenguez2022_AD/GCST90027158_buildGRCh38.tsv.gz",
            "build": "38",
            "sep": "\t",
            "neg_log10_p": False,
            "is_binary": True,
            "cols": {
                "rsid": "variant_id", "chr": "chromosome", "pos": "base_pair_location",
                "ea": "effect_allele", "oa": "other_allele",
                "beta": "beta", "se": "standard_error", "pval": "p_value",
            },
        },
        {
            "name": "HERMES_Heart_Failure",
            "path": "data/raw/SubprojectB_GWAS/HERMES2020_HF/31919418-GCST009541-EFO_0003144.h.tsv.gz",
            "build": "38",
            "sep": "\t",
            "neg_log10_p": False,
            "is_binary": True,
            "cols": {
                "rsid": "hm_rsid", "chr": "hm_chrom", "pos": "hm_pos",
                "ea": "hm_effect_allele", "oa": "hm_other_allele",
                "beta": "hm_beta", "se": "standard_error", "pval": "p_value",
            },
        },
        {
            "name": "BIG40_WMH_Volume",
            "path": "data/raw/SubprojectB_GWAS/BIG40_BrainMRI/1437.txt.gz",
            "build": "37",
            "sep": " ",
            "neg_log10_p": True,
            "is_binary": False,
            "cols": {
                "rsid": "rsid", "chr": "chr", "pos": "pos",
                "ea": "a2", "oa": "a1",  # In BIG40, a2 is effect allele
                "beta": "beta", "se": "se", "pval": "pval(-log10)",
            },
        },
        {
            "name": "BIG40_Left_Hippocampus",
            "path": "data/raw/SubprojectB_GWAS/BIG40_BrainMRI/0019.txt.gz",
            "build": "37",
            "sep": " ",
            "neg_log10_p": True,
            "is_binary": False,
            "cols": {
                "rsid": "rsid", "chr": "chr", "pos": "pos",
                "ea": "a2", "oa": "a1",
                "beta": "beta", "se": "se", "pval": "pval(-log10)",
            },
        },
        {
            "name": "BIG40_Right_Hippocampus",
            "path": "data/raw/SubprojectB_GWAS/BIG40_BrainMRI/0020.txt.gz",
            "build": "37",
            "sep": " ",
            "neg_log10_p": True,
            "is_binary": False,
            "cols": {
                "rsid": "rsid", "chr": "chr", "pos": "pos",
                "ea": "a2", "oa": "a1",
                "beta": "beta", "se": "se", "pval": "pval(-log10)",
            },
        },
    ]

    results = []
    for sp in specs:
        print(f"Scanning {sp['name']} ...", flush=True)
        t_pos = target_hg38 if sp["build"] == "38" else target_hg37
        hits_rs, hits_cp = scan_tsv_gz(
            sp["path"], target_rsids, t_pos, sp["cols"],
            pos_build=sp["build"], neg_log10_p=sp["neg_log10_p"], sep=sp["sep"]
        )
        for _, row in ivs.iterrows():
            rs = str(row["SNP"])
            pos_val = row["pos_hg38"] if sp["build"] == "38" else row["pos_hg37"]
            cp = (str(row["chr"]), str(int(pos_val))) if pd.notna(pos_val) else ("", "")
            h = hits_rs.get(rs) or hits_cp.get(cp)
            if not h:
                continue
            ea_exp = str(row["effect_allele"]).upper()
            oa_exp = str(row["other_allele"]).upper()
            if ea_exp == h["out_ea"] and oa_exp == h["out_oa"]:
                sign = 1.0
            elif ea_exp == h["out_oa"] and oa_exp == h["out_ea"]:
                sign = -1.0
            else:
                continue
            b_mr = (h["out_beta"] * sign) / float(row["beta"])
            se_mr = abs(h["out_se"] / float(row["beta"]))
            p_mr = 2 * norm.sf(abs(b_mr / se_mr))
            results.append({
                "exposure": row["gene_symbol"],
                "SNP": rs,
                "f_stat": round(row["f_stat"], 2),
                "outcome": sp["name"],
                "beta_mr": b_mr,
                "se_mr": se_mr,
                "OR": math.exp(b_mr) if sp["is_binary"] else np.nan,
                "pval_mr": p_mr,
            })

    res_df = pd.DataFrame(results)
    if len(res_df) > 0:
        res_df["fdr_bh"] = calc_bh_fdr(res_df["pval_mr"].values)
        res_df = res_df.sort_values("pval_mr")

    os.makedirs("results/tables", exist_ok=True)
    out_path = "results/tables/subprojectB_cross_organ_mr_17proteins.csv"
    res_df.to_csv(out_path, index=False, encoding="utf-8-sig")
    print(f"\nSaved {len(res_df)} Subproject B cross-organ MR results -> {out_path}")
    print("\nTop hits (pval_mr < 0.05):")
    print(res_df[res_df["pval_mr"] < 0.05][["exposure", "outcome", "beta_mr", "OR", "pval_mr", "fdr_bh"]].to_string(index=False))


if __name__ == "__main__":
    main()

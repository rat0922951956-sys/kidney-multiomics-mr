#!/usr/bin/env python3
"""
10_nmr_reverse_mr.py
Reverse MR (CKDGen eGFRcrea and CKDGen uACR -> 10 Nightingale NMR metabolites)
using OpenGWAS v2 API associations + local CKDGen genome-wide significant IVs.
Separates true metabolic causal drivers from GFR/albuminuria-driven reverse effects.
"""

import gzip
import math
import os
import numpy as np
import pandas as pd
import requests
from scipy.stats import norm, chi2


def ivw_re(bx, by, sy):
    w = 1.0 / (sy ** 2)
    b_ivw = np.sum(w * bx * by) / np.sum(w * (bx ** 2))
    q_stat = np.sum(w * ((by - b_ivw * bx) ** 2))
    df = max(len(bx) - 1, 1)
    sigma2 = max(q_stat / df, 1.0) if len(bx) > 1 else 1.0
    se_ivw = math.sqrt(sigma2 / np.sum(w * (bx ** 2)))
    p_ivw = float(2 * norm.sf(abs(b_ivw / se_ivw)))
    return float(b_ivw), float(se_ivw), p_ivw


def extract_gws_ckdgen(path, sep, cols):
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\r\n").split(sep)
        idx = {c.lower(): i for i, c in enumerate(header)}
        rs_i = idx[cols["rsid"].lower()]
        c_i = idx[cols["chr"].lower()]
        p_i = idx[cols["pos"].lower()]
        ea_i = idx[cols["ea"].lower()]
        oa_i = idx[cols["oa"].lower()]
        b_i = idx[cols["beta"].lower()]
        s_i = idx[cols["se"].lower()]
        pv_i = idx[cols["pval"].lower()]

        for line in f:
            parts = line.rstrip("\r\n").split(sep)
            try:
                pv = float(parts[pv_i])
                if pv >= 5e-8:
                    continue
                rs = parts[rs_i]
                if not rs.startswith("rs"):
                    continue
                ch = parts[c_i].lstrip("0").replace("chr", "")
                po = int(parts[p_i])
                if ch == "6" and 25000000 <= po <= 34000000:
                    continue
                beta = float(parts[b_i])
                se = float(parts[s_i])
                if se <= 0 or (beta / se) ** 2 <= 10:
                    continue
                rows.append({
                    "rsid": rs,
                    "chr": ch,
                    "pos": po,
                    "ea": parts[ea_i].upper(),
                    "oa": parts[oa_i].upper(),
                    "beta": beta,
                    "se": se,
                    "pval": pv,
                })
            except (ValueError, IndexError):
                continue
    return pd.DataFrame(rows)


def clump_via_opengwas(df, tok, r2=0.001, kb=10000):
    """Clump via OpenGWAS /api/ld_clump in chunks or fallback to distance pruning (10 Mb) if needed."""
    hdr = {"Authorization": f"Bearer {tok}"}
    # Pre-prune by 1 Mb window keeping lowest pval to stay fast and under API payload limits
    df = df.sort_values("pval").copy()
    kept = []
    last_pos = {}
    for _, r in df.iterrows():
        ch = r["chr"]
        po = r["pos"]
        if any(abs(po - p0) < 500000 for p0 in last_pos.get(ch, [])):
            continue
        last_pos.setdefault(ch, []).append(po)
        kept.append(r)
    pruned = pd.DataFrame(kept)

    # Fine LD clump via OpenGWAS ld_clump
    rsids = list(pruned["rsid"])
    pvals = list(pruned["pval"])
    r = requests.post(
        "https://api.opengwas.io/api/ld_clump",
        headers=hdr,
        json={"rsid": rsids, "pval": pvals, "pthresh": 5e-8, "r2": r2, "kb": kb, "pop": "EUR"},
        timeout=60,
    )
    if r.ok:
        clumped_rs = {x["rsid"] for x in r.json()}
        return pruned[pruned["rsid"].isin(clumped_rs)].copy()
    return pruned


def fetch_opengwas_associations(rsids, outcome_ids, tok):
    hdr = {"Authorization": f"Bearer {tok}"}
    all_assoc = []
    chunk_size = max(1, 64 // max(1, len(outcome_ids)))
    for i in range(0, len(rsids), chunk_size):
        chunk = rsids[i:i + chunk_size]
        r = requests.post(
            "https://api.opengwas.io/api/associations",
            headers=hdr,
            json={"variant": chunk, "id": outcome_ids, "proxies": 0},
            timeout=60,
        )
        if r.ok:
            all_assoc.extend(r.json())
        else:
            print(f"  assoc chunk {i} error {r.status_code}: {r.text[:150]}")
    return pd.DataFrame(all_assoc)


def main():
    tok = os.environ.get("OPENGWAS_JWT", "")
    if not tok:
        raise RuntimeError("OPENGWAS_JWT environment variable is required.")

    nmr_map = pd.read_csv("data/processed/nmr_10metabolites_opengwas_map.csv")
    outcome_ids = list(nmr_map["opengwas_id"])
    id_to_feat = dict(zip(nmr_map["opengwas_id"], nmr_map["du2026_feature"]))

    exposures = [
        ("CKDGen_eGFRcrea", "data/raw/CKDGen/Stanzick2021/metal_eGFR_meta1.TBL.map.annot.gc.gz", "\t",
         {"rsid": "RSID", "chr": "chr", "pos": "pos", "ea": "Allele1", "oa": "Allele2", "beta": "Effect", "se": "StdErr", "pval": "P.value"}),
        ("CKDGen_uACR", "data/raw/CKDGen/Teumer2019/formatted_20170711-UACR_overall-ALL-nstud_27-sumMac_400.tbl.rsid.gz", " ",
         {"rsid": "RSID", "chr": "Chr", "pos": "Pos_b37", "ea": "Allele1", "oa": "Allele2", "beta": "Effect", "se": "StdErr", "pval": "P-value"}),
    ]

    rev_rows = []
    for exp_name, path, sep, cmap in exposures:
        print(f"Extracting GWS IVs from {exp_name} ...", flush=True)
        gws = extract_gws_ckdgen(path, sep, cmap)
        clumped = clump_via_opengwas(gws, tok)
        print(f"  {exp_name}: {len(gws)} GWS -> {len(clumped)} clumped IVs")

        assoc = fetch_opengwas_associations(list(clumped["rsid"]), outcome_ids, tok)
        print(f"  {exp_name}: fetched {len(assoc)} association rows")
        if len(assoc) == 0:
            continue

        for gid, grp in assoc.groupby("id"):
            merged = clumped.merge(grp, on="rsid", suffixes=("_exp", "_out"))
            bx_l, by_l, sy_l = [], [], []
            for _, row in merged.iterrows():
                ea_e, oa_e = str(row["ea_exp"]).upper(), str(row["oa"]).upper()
                ea_o, oa_o = str(row["ea_out"]).upper(), str(row["nea"]).upper()
                if ea_e == ea_o and oa_e == oa_o:
                    sign = 1.0
                elif ea_e == oa_o and oa_e == ea_o:
                    sign = -1.0
                else:
                    continue
                try:
                    bx_l.append(float(row["beta_exp"]))
                    by_l.append(float(row["beta_out"]) * sign)
                    sy_l.append(float(row["se_out"]))
                except (ValueError, TypeError):
                    continue
            if len(bx_l) < 3:
                continue
            b_ivw, se_ivw, p_ivw = ivw_re(np.array(bx_l), np.array(by_l), np.array(sy_l))
            rev_rows.append({
                "reverse_exposure": exp_name,
                "metabolite": id_to_feat.get(gid, gid),
                "n_snps": len(bx_l),
                "rev_beta_ivw": b_ivw,
                "rev_se_ivw": se_ivw,
                "rev_pval_ivw": p_ivw,
            })

    rev_df = pd.DataFrame(rev_rows).sort_values("rev_pval_ivw")
    out_path = "results/tables/nmr_10metabolites_reverse_mr.csv"
    rev_df.to_csv(out_path, index=False, encoding="utf-8-sig")
    print(f"\nSaved {len(rev_df)} NMR Reverse MR results -> {out_path}")
    print("\nReverse MR results (pval < 0.05):")
    print(rev_df[rev_df["rev_pval_ivw"] < 0.05].to_string(index=False))


if __name__ == "__main__":
    main()

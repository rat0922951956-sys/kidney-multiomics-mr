#!/usr/bin/env python3
"""
03_opentargets_drug_repurposing.py
Query the Open Targets Platform GraphQL API v4 for candidate renal target genes,
retrieve tractability and known drug mechanisms/clinical phases, and perform
MR-direction matching for kidney drug repurposing and nephrotoxicity alerting.

Direction matching logic:
  - If MR OR > 1 (elevated protein increases kidney disease risk):
      * Beneficial / Repurposing candidate = Inhibitor / Antagonist / Blocker / Negative modulator
      * Alert / Potential risk signal      = Agonist / Activator / Positive modulator
  - If MR OR < 1 (elevated protein is protective):
      * Beneficial / Repurposing candidate = Agonist / Activator / Positive modulator
      * Alert / Potential risk signal      = Inhibitor / Antagonist / Blocker

Usage:
  python scripts/03_opentargets_drug_repurposing.py --genes HAVCR1,FAP,ITGAM
  python scripts/03_opentargets_drug_repurposing.py --mr_csv results/tables/mr_summary.csv --out results/tables/drug_repurposing_candidates.csv
"""

import argparse
import os
import sys
from typing import Dict, List, Optional, Tuple

import pandas as pd
import requests

OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

SEARCH_TARGET_QUERY = """
query SearchTarget($symbol: String!) {
  search(queryString: $symbol, entityNames: ["target"], page: {index: 0, size: 5}) {
    hits {
      id
      name
      entity
    }
  }
}
"""

TARGET_DRUGS_QUERY = """
query TargetDrugs($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    approvedName
    tractability {
      label
      modality
      value
    }
    drugAndClinicalCandidates {
      count
      rows {
        id
        maxClinicalStage
        drug {
          id
          name
          drugType
          maximumClinicalStage
          mechanismsOfAction {
            rows {
              mechanismOfAction
              actionType
              targets {
                id
                approvedSymbol
              }
            }
          }
        }
        diseases {
          diseaseFromSource
          disease {
            id
            name
          }
        }
      }
    }
  }
}
"""

INHIBITOR_KEYWORDS = (
    "inhibitor",
    "antagonist",
    "blocker",
    "negative modulator",
    "antisense",
    "degrader",
    "neutralising",
    "neutralizing",
)
ACTIVATOR_KEYWORDS = (
    "agonist",
    "activator",
    "positive modulator",
    "stimulator",
    "inducer",
)


def post_graphql(query: str, variables: dict, timeout: int = 20) -> dict:
    """Execute a GraphQL POST request against Open Targets API v4."""
    resp = requests.post(
        OT_GRAPHQL_URL,
        json={"query": query, "variables": variables},
        headers={"Content-Type": "application/json"},
        timeout=timeout,
    )
    resp.raise_for_status()
    payload = resp.json()
    if "errors" in payload:
        raise RuntimeError(f"GraphQL errors: {payload['errors']}")
    return payload.get("data", {})


def resolve_ensembl_id(symbol: str) -> Optional[str]:
    """Resolve an approved gene symbol to its Ensembl target ID via Open Targets search."""
    data = post_graphql(SEARCH_TARGET_QUERY, {"symbol": symbol})
    hits = (data.get("search") or {}).get("hits") or []
    sym_upper = symbol.strip().upper()
    for hit in hits:
        if (hit.get("name") or "").strip().upper() == sym_upper:
            return hit.get("id")
    return hits[0].get("id") if hits else None


def classify_moa_direction(moa: str) -> str:
    """Classify a mechanism-of-action string into Inhibitor, Activator, or Other."""
    moa_l = (moa or "").lower()
    if any(k in moa_l for k in INHIBITOR_KEYWORDS):
        return "Inhibitor/Antagonist"
    if any(k in moa_l for k in ACTIVATOR_KEYWORDS):
        return "Agonist/Activator"
    return "Other/Unknown"


def match_mr_direction(mr_or: Optional[float], moa_class: str) -> str:
    """Match MR causal direction against drug pharmacology."""
    if mr_or is None or pd.isna(mr_or):
        return "MR_OR_Not_Provided"
    if mr_or > 1.0:
        if moa_class == "Inhibitor/Antagonist":
            return "Concordant_Repurposing_Candidate"
        if moa_class == "Agonist/Activator":
            return "Discordant_Potential_Renal_Risk_Alert"
    elif mr_or < 1.0:
        if moa_class == "Agonist/Activator":
            return "Concordant_Repurposing_Candidate"
        if moa_class == "Inhibitor/Antagonist":
            return "Discordant_Potential_Renal_Risk_Alert"
    return "Direction_Indeterminate"


def summarize_tractability(tract_list: List[dict]) -> str:
    """Summarize positive tractability modalities (e.g., SM, AB, PR)."""
    if not tract_list:
        return "None"
    pos = sorted({f"{t.get('modality')}:{t.get('label')}" for t in tract_list if t.get("value") is True})
    return "; ".join(pos) if pos else "None"


def extract_target_moa(drug_obj: dict, ensembl_id: str) -> Tuple[str, str]:
    """Extract (mechanismOfAction, actionType) specific to the queried Ensembl target."""
    moa_rows = ((drug_obj.get("mechanismsOfAction") or {}).get("rows")) or []
    matched_moa: List[str] = []
    matched_act: List[str] = []
    for m in moa_rows:
        t_ids = {t.get("id") for t in (m.get("targets") or []) if t.get("id")}
        if not t_ids or ensembl_id in t_ids:
            if m.get("mechanismOfAction"):
                matched_moa.append(m["mechanismOfAction"])
            if m.get("actionType"):
                matched_act.append(m["actionType"])
    if not matched_moa and moa_rows:
        matched_moa = [m.get("mechanismOfAction", "") for m in moa_rows if m.get("mechanismOfAction")]
        matched_act = [m.get("actionType", "") for m in moa_rows if m.get("actionType")]
    return "; ".join(dict.fromkeys(matched_moa)), "; ".join(dict.fromkeys(matched_act))


def query_target_drugs(symbol: str, mr_or: Optional[float] = None) -> List[Dict]:
    """Fetch Open Targets tractability and clinical/drug candidates for one gene symbol."""
    ensembl_id = resolve_ensembl_id(symbol)
    if not ensembl_id:
        return [{
            "gene_symbol": symbol,
            "ensembl_id": None,
            "mr_or": mr_or,
            "tractability": "Not_Found",
            "drug_id": None,
            "drug_name": None,
            "drug_type": None,
            "max_clinical_stage": None,
            "target_max_clinical_stage": None,
            "action_type": None,
            "mechanism_of_action": None,
            "moa_direction": None,
            "direction_match": "Target_Not_Found",
            "indication": None,
        }]

    data = post_graphql(TARGET_DRUGS_QUERY, {"ensemblId": ensembl_id})
    target = data.get("target") or {}
    tract_summary = summarize_tractability(target.get("tractability") or [])
    known_rows = ((target.get("drugAndClinicalCandidates") or {}).get("rows")) or []

    if not known_rows:
        return [{
            "gene_symbol": target.get("approvedSymbol") or symbol,
            "ensembl_id": ensembl_id,
            "mr_or": mr_or,
            "tractability": tract_summary,
            "drug_id": None,
            "drug_name": None,
            "drug_type": None,
            "max_clinical_stage": None,
            "target_max_clinical_stage": None,
            "action_type": None,
            "mechanism_of_action": None,
            "moa_direction": None,
            "direction_match": "No_Known_Drugs_Yet",
            "indication": None,
        }]

    records: List[Dict] = []
    for row in known_rows:
        drug = row.get("drug") or {}
        moa, action_type = extract_target_moa(drug, ensembl_id)
        moa_dir = classify_moa_direction(f"{moa} {action_type}")
        disease_items = row.get("diseases") or []
        indications = sorted({
            (d.get("disease") or {}).get("name") or d.get("diseaseFromSource")
            for d in disease_items
            if (d.get("disease") or {}).get("name") or d.get("diseaseFromSource")
        })
        records.append({
            "gene_symbol": target.get("approvedSymbol") or symbol,
            "ensembl_id": ensembl_id,
            "mr_or": mr_or,
            "tractability": tract_summary,
            "drug_id": drug.get("id"),
            "drug_name": drug.get("name"),
            "drug_type": drug.get("drugType"),
            "max_clinical_stage": drug.get("maximumClinicalStage"),
            "target_max_clinical_stage": row.get("maxClinicalStage"),
            "action_type": action_type or None,
            "mechanism_of_action": moa or None,
            "moa_direction": moa_dir,
            "direction_match": match_mr_direction(mr_or, moa_dir),
            "indication": "; ".join(indications[:10]) if indications else None,
        })
    return records


def load_targets_from_args(genes_arg: str, mr_csv: Optional[str]) -> List[Tuple[str, Optional[float]]]:
    """Load (gene_symbol, mr_or) pairs either from an MR CSV table or comma-separated genes."""
    if mr_csv:
        df = pd.read_csv(mr_csv)
        gene_col = next((c for c in ["gene_symbol", "feature", "exposure", "target"] if c in df.columns), None)
        if not gene_col:
            raise ValueError(f"Could not find a gene/exposure column in {mr_csv}")
        or_col = next((c for c in ["or", "OR", "mr_or"] if c in df.columns), None)
        pairs = []
        for _, r in df.iterrows():
            g = str(r[gene_col]).strip()
            val = float(r[or_col]) if (or_col and pd.notna(r[or_col])) else None
            if g:
                pairs.append((g, val))
        return pairs

    # Default demo set: verified Du et al. renal anchors (elevated -> risk OR > 1)
    genes = [g.strip() for g in genes_arg.split(",") if g.strip()]
    return [(g, 1.20 if g in {"HAVCR1", "FAP", "ITGAM"} else None) for g in genes]


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Query Open Targets API v4 for kidney drug repurposing & direction matching."
    )
    parser.add_argument(
        "--genes",
        default="HAVCR1,FAP,ITGAM",
        help="Comma-separated gene symbols (default: HAVCR1,FAP,ITGAM).",
    )
    parser.add_argument(
        "--mr_csv",
        default=None,
        help="Optional CSV containing MR results (gene_symbol/feature/exposure and optional OR column).",
    )
    parser.add_argument(
        "--out",
        default="results/tables/drug_repurposing_candidates.csv",
        help="Output CSV path.",
    )
    args = parser.parse_args()

    targets = load_targets_from_args(args.genes, args.mr_csv)
    all_rows: List[Dict] = []
    for sym, mr_or in targets:
        print(f"[OpenTargets] Querying {sym} (MR OR={mr_or}) ...", file=sys.stderr)
        all_rows.extend(query_target_drugs(sym, mr_or))

    out_df = pd.DataFrame(all_rows).drop_duplicates()
    out_dir = os.path.dirname(args.out)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    out_df.to_csv(args.out, index=False, encoding="utf-8-sig")

    print(f"Saved {len(out_df)} target-drug records -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

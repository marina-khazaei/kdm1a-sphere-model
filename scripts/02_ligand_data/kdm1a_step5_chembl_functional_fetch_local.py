import os
#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- STEP 5: broaden ChEMBL to functional assays
# for the "one-sided" proteins (100% binder, zero non-binder evidence)
#
# One-time setup in Terminal:
#     pip3 install requests pandas
#
# Run from your KDM1A_compartment_analysis folder:
#     python3 kdm1a_step5_chembl_functional_fetch_local.py
#
# WHY THIS STEP EXISTS
# ---------------------
# In v3, 67 of the 143 proteins with ANY ligand evidence have ZERO
# non-binder (0) records -- every hit is a binder. 61 of those 67 got
# their only evidence from a single PDB co-crystallized structure,
# and PDB structurally can never contribute a negative (a protein
# simply never having been crystallized with a compound doesn't mean
# it doesn't bind).
#
# Separately, every ChEMBL fetch in this whole project so far
# (original notebook, Step 1, and this pipeline) has hardcoded
# assay_type="B" (binding assays only) -- verified directly in
# kdm1a_gapfill_step1_fetch_local.py line 207. ChEMBL also has
# assay_type="F" (functional assays: cell-based potency/inhibition
# assays), which were never queried. Functional assays are exactly
# the kind of data that reports an explicit high IC50/EC50 (a real
# non-binder under the already-adopted <=1000nM / >=10000nM numeric
# cutoff), so this is a genuinely new, real source of negative
# evidence -- not just re-asking the same question.
#
# Of the 67 one-sided proteins, 43 have a resolvable ChEMBL SINGLE
# PROTEIN target (pulled directly from v3's ChEMBL_target_resolution
# sheet, verified live). The other 24 have no ChEMBL target at all,
# so this step can't add anything for them -- their only evidence
# came from BindingDB or PDB, and BindingDB already reports every
# affinity type it has (no assay-type restriction to broaden there).
#
# CLASSIFICATION: identical numeric cutoff already used for the whole
# matrix (BINDER <= 1000 nM, NON-BINDER >= 10000 nM, Ki/Kd/IC50/EC50/
# ED50 only) -- kept consistent with v2/v3, not a new rule.
#
# Saves gapfill_intermediate/step5_chembl_functional_evidence.csv and
# step5_status.csv. Safe to re-run: only retries genes with a prior
# FAILED status (a prior OK/no-error result is not re-fetched).
# ============================================================

import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests
from requests.adapters import HTTPAdapter

BASE_DIR = Path.cwd()
OUT_DIR = BASE_DIR / "gapfill_intermediate"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
CHEMBL_MAX_PAGES = 5          # matches the rest of this pipeline's per-target cap
REQUEST_TIMEOUT = 90
FETCH_WORKERS = 6

BINDER_CUTOFF_NM = 1000.0
NONBINDER_CUTOFF_NM = 10000.0
POTENCY_TYPES = ("Ki", "Kd", "IC50", "EC50", "ED50")
_UNIT_TO_NM = {"nm": 1.0, "um": 1_000.0, "micromolar": 1_000.0, "mm": 1_000_000.0,
               "pm": 0.001, "m": 1_000_000_000.0}

# The 43 "one-sided" (100% binder, 0 non-binder) proteins that have a resolvable
# ChEMBL SINGLE PROTEIN target -- pulled directly from v3's ChEMBL_target_resolution
# sheet on 2026-08-04.
FUNCTIONAL_TARGETS = [
    ("SMARCA5", "O60264", "CHEMBL6066387"), ("SAP18", "O00422", "CHEMBL5725107"),
    ("HNRNPC", "P07910", "CHEMBL2216742"), ("TAF6", "P49848", "CHEMBL5465548"),
    ("KHDRBS1", "Q07666", "CHEMBL1795190"), ("EFTUD2", "Q15029", "CHEMBL5725038"),
    ("UBE3C", "Q15386", "CHEMBL6067433"), ("PPP6R3", "Q5H9R7", "CHEMBL4105773"),
    ("RNF168", "Q8IYW5", "CHEMBL5169175"), ("SYMPK", "Q92797", "CHEMBL6066161"),
    ("SMARCC1", "Q92922", "CHEMBL5725104"), ("CDC5L", "Q99459", "CHEMBL6067407"),
    ("TRIM4", "Q9C037", "CHEMBL6067377"), ("EML4", "Q9HC35", "CHEMBL1075114"),
    ("COPS3", "Q9UNS2", "CHEMBL6066248"), ("DVL2", "O14641", "CHEMBL1255125"),
    ("SEC16A", "O15027", "CHEMBL4295654"), ("TXNL1", "O43396", "CHEMBL4295663"),
    ("VPS4B", "O75351", "CHEMBL2311229"), ("FLNB", "O75369", "CHEMBL4295677"),
    ("MYCBP2", "O75592", "CHEMBL6067006"), ("ABCD3", "P28288", "CHEMBL6066926"),
    ("CRK", "P46108", "CHEMBL5005"), ("PXN", "P49023", "CHEMBL5715"),
    ("AHNAK", "Q09666", "CHEMBL4296008"), ("GOLGA3", "Q08378", "CHEMBL6067099"),
    ("DCTN1", "Q14203", "CHEMBL6067281"), ("RPL38", "P63173", "CHEMBL6067551"),
    ("UBR4", "Q5T4S7", "CHEMBL4295851"), ("HUWE1", "Q7Z6Z7", "CHEMBL4295881"),
    ("ZBTB33", "Q86T24", "CHEMBL5069376"), ("RAD50", "Q92878", "CHEMBL5725155"),
    ("MED12", "Q93074", "CHEMBL5724623"), ("MCCC1", "Q96RQ3", "CHEMBL6196116"),
    ("TNKS1BP1", "Q9C0C2", "CHEMBL4295939"), ("PSMD1", "Q99460", "CHEMBL1934"),
    ("WDR26", "Q9H7D7", "CHEMBL5725059"), ("CHD8", "Q9HCK8", "CHEMBL6066165"),
    ("COPG2", "Q9UBF2", "CHEMBL6067321"), ("NXF1", "Q9UBU9", "CHEMBL6067072"),
    ("CDC23", "Q9UJX2", "CHEMBL6067364"), ("CD2AP", "Q9Y5K6", "CHEMBL5465369"),
    ("SEC23IP", "Q9Y6Y8", "CHEMBL6066475"),
]

_session = requests.Session()
# RCSB and PubChem ask for a contact address in the User-Agent so they can
# reach you about heavy usage. Set CONTACT_EMAIL in your environment; no
# address is hard-coded here, because this file is public.
CONTACT_EMAIL = os.environ.get("CONTACT_EMAIL", "your.email@institution.edu")

_session.headers.update({
    "User-Agent": f"KDM1A-ligand-matrix-research-script/1.0 ({CONTACT_EMAIL})",
    "Accept": "application/json",
})
_session.mount("https://", HTTPAdapter(pool_connections=20, pool_maxsize=20))


def to_nM(standard_type, value, unit):
    if standard_type not in POTENCY_TYPES:
        return None
    if value is None or unit is None or (isinstance(value, float) and pd.isna(value)):
        return None
    factor = _UNIT_TO_NM.get(str(unit).strip().lower())
    if factor is None:
        return None
    try:
        v = float(value) * factor
    except (TypeError, ValueError):
        return None
    return v if v > 0 else None


def fetch_chembl_functional_activities(target_chembl_id):
    records, url, params, page = [], f"{CHEMBL_BASE}/activity.json", \
        {"target_chembl_id": target_chembl_id, "assay_type": "F", "limit": 1000}, 0
    while url and page < CHEMBL_MAX_PAGES:
        try:
            r = _session.get(url, params=params if page == 0 else None, timeout=REQUEST_TIMEOUT)
            r.raise_for_status()
            data = r.json()
        except requests.RequestException as e:
            return records, str(e)
        records.extend(data.get("activities", []))
        next_path = data.get("page_meta", {}).get("next")
        url = f"https://www.ebi.ac.uk{next_path}" if next_path else None
        params = None
        page += 1
        time.sleep(0.1)
    return records, None


def fetch_one(gene, accession, target_chembl_id):
    acts, error = fetch_chembl_functional_activities(target_chembl_id)
    if error:
        return gene, accession, [], error
    rows = []
    for rec in acts:
        std_type = rec.get("standard_type")
        value_nm = to_nM(std_type, rec.get("standard_value"), rec.get("standard_units"))
        rows.append({
            "Protein_gene": gene, "UniProt_ID": accession, "Source": "ChEMBL_functional",
            "Ligand_ChEMBL_ID": rec.get("molecule_chembl_id"), "Ligand_BindingDB_ID": None,
            "Raw_SMILES": rec.get("canonical_smiles"), "Standard_type": std_type,
            "Standard_relation": rec.get("standard_relation"), "Standard_value": rec.get("standard_value"),
            "Standard_units": rec.get("standard_units"), "Standard_Value_nM": value_nm,
            "Assay_chembl_id": rec.get("assay_chembl_id"), "Document_chembl_id": rec.get("document_chembl_id"),
        })
    return gene, accession, rows, None


def main():
    evidence_path = OUT_DIR / "step5_chembl_functional_evidence.csv"
    status_path = OUT_DIR / "step5_status.csv"

    prior_status = pd.read_csv(status_path) if status_path.exists() else pd.DataFrame(
        columns=["gene", "status", "n_records", "last_error"])
    ok_genes = set(prior_status[prior_status.get("status") == "OK"].get("gene", [])) if len(prior_status) else set()
    todo = [(g, a, t) for g, a, t in FUNCTIONAL_TARGETS if g not in ok_genes]

    print("=" * 70)
    print(f"Fetching ChEMBL functional-assay (assay_type=F) activities for "
          f"{len(todo)}/{len(FUNCTIONAL_TARGETS)} protein(s) ({FETCH_WORKERS} at a time)...")
    print("=" * 70)

    all_rows, status_rows = [], []
    with ThreadPoolExecutor(max_workers=FETCH_WORKERS) as pool:
        futures = {pool.submit(fetch_one, g, a, t): (g, a, t) for g, a, t in todo}
        for future in as_completed(futures):
            gene, accession, rows, error = future.result()
            if error:
                print(f"  {gene:10s} -> [ERROR] {error}")
                status_rows.append({"gene": gene, "status": "FAILED", "n_records": 0, "last_error": error})
                continue
            all_rows.extend(rows)
            n_neg = sum(1 for r in rows if r["Standard_Value_nM"] is not None and r["Standard_Value_nM"] >= NONBINDER_CUTOFF_NM)
            n_pos = sum(1 for r in rows if r["Standard_Value_nM"] is not None and r["Standard_Value_nM"] <= BINDER_CUTOFF_NM)
            print(f"  {gene:10s} -> {len(rows)} functional record(s) (usable-binder={n_pos}, usable-nonbinder={n_neg})  [OK]")
            status_rows.append({"gene": gene, "status": "OK", "n_records": len(rows), "last_error": None})

    EV_COLUMNS = ["Protein_gene", "UniProt_ID", "Source", "Ligand_ChEMBL_ID", "Ligand_BindingDB_ID",
                  "Raw_SMILES", "Standard_type", "Standard_relation", "Standard_value", "Standard_units",
                  "Standard_Value_nM", "Assay_chembl_id", "Document_chembl_id"]

    def _safe_read_csv(path, columns):
        if not path.exists() or path.stat().st_size == 0:
            return pd.DataFrame(columns=columns)
        try:
            return pd.read_csv(path)
        except pd.errors.EmptyDataError:
            return pd.DataFrame(columns=columns)

    new_df = pd.DataFrame(all_rows) if all_rows else pd.DataFrame(columns=EV_COLUMNS)
    evidence_df = pd.concat([_safe_read_csv(evidence_path, EV_COLUMNS), new_df], ignore_index=True)
    evidence_df.to_csv(evidence_path, index=False)

    new_status = pd.DataFrame(status_rows)
    status_df = pd.concat([prior_status, new_status], ignore_index=True) if len(prior_status) else new_status
    if len(status_df):
        status_df = status_df.drop_duplicates(subset=["gene"], keep="last").reset_index(drop=True)
    status_df.to_csv(status_path, index=False)

    n_ok = int((status_df["status"] == "OK").sum()) if len(status_df) else 0
    n_failed = int((status_df["status"] == "FAILED").sum()) if len(status_df) else 0
    total_neg = int((pd.to_numeric(evidence_df["Standard_Value_nM"], errors="coerce") >= NONBINDER_CUTOFF_NM).sum())
    total_pos = int((pd.to_numeric(evidence_df["Standard_Value_nM"], errors="coerce") <= BINDER_CUTOFF_NM).sum())

    print(f"\nSaved step5_chembl_functional_evidence.csv ({len(evidence_df)} total records).")
    print(f"{n_ok}/{len(FUNCTIONAL_TARGETS)} gene(s) OK, {n_failed} FAILED.")
    print(f"Across all fetched records: {total_pos} usable binder-supporting, {total_neg} usable non-binder-supporting "
          f"(under <=1000nM / >=10000nM). The rest are grey-zone potency or non-potency assay types.")
    print("\nNext: run kdm1a_step6_merge_chembl_functional_v4_local.py")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# ============================================================
# LIGAND MATRIX -- STEP 1 of 3: UniProt mapping + ChEMBL activities (TERMINAL VERSION)
#
# One-time setup in Terminal:
#     pip3 install requests pandas
#
# Run from the folder you want everything saved in (e.g. your
# KDM1A_compartment_analysis folder):
#     cd "/path/to/KDM1A_compartment_analysis"
#     python3 ligand_matrix_step1_chembl_local.py
#
# Maps all 35 cell-death proteins to UniProt accessions (reusing the
# primary-name-preference disambiguation logic that fixed the MIF/AMH
# bug earlier in this project), then pulls ALL ChEMBL Ki/Kd/IC50/EC50
# activity records for each mapped target. Saves two files in the
# current folder so Steps 2 and 3 can run independently:
#   intermediate/40_target_mapping.csv
#   intermediate/41_chembl_evidence_raw.csv
#
# Run this first. Step 2 (BindingDB) reads the target mapping this
# script saves, so it doesn't need to re-query UniProt.
# ============================================================

import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
import requests

BASE_DIR = Path.cwd()
INTERMEDIATE_DIR = BASE_DIR / "intermediate"
INTERMEDIATE_DIR.mkdir(parents=True, exist_ok=True)

# ============================================================
# CONFIG
# ============================================================
PROTEIN_LIST = [
    ("Apoptosis", "CASP8"), ("Apoptosis", "CASP10"), ("Apoptosis", "CASP9"),
    ("Apoptosis", "CASP3"), ("Apoptosis", "CASP7"), ("Apoptosis", "CASP6"),
    ("Apoptosis", "CASP2"), ("Apoptosis", "FADD"), ("Apoptosis", "BID"),
    ("Apoptosis", "BAX"), ("Apoptosis", "BAK1"), ("Apoptosis", "CYCS"),
    ("Apoptosis", "APAF1"), ("Apoptosis", "CFLAR"),
    ("Necroptosis", "RIPK1"), ("Necroptosis", "RIPK3"), ("Necroptosis", "MLKL"),
    ("Necroptosis", "TNFRSF1A"), ("Necroptosis", "TICAM1"),
    ("Pyroptosis", "GSDMA"), ("Pyroptosis", "GSDMB"), ("Pyroptosis", "GSDMC"),
    ("Pyroptosis", "GSDMD"), ("Pyroptosis", "GSDME"), ("Pyroptosis", "CASP1"),
    ("Pyroptosis", "CASP4"), ("Pyroptosis", "CASP5"),
    ("Ferroptosis", "GPX4"), ("Ferroptosis", "SLC7A11"), ("Ferroptosis", "AIFM2"),
    ("Ferroptosis", "DHODH"), ("Ferroptosis", "GCH1"),
    ("Parthanatos", "PARP1"), ("Parthanatos", "AIFM1"), ("Parthanatos", "MIF"),
]

UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"
CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data"
CHEMBL_ACTIVITY_TYPES = ["Ki", "Kd", "IC50", "EC50"]
MAX_WORKERS = 5
REQUEST_TIMEOUT = 60
CHEMBL_PAGE_SIZE = 1000

_session = requests.Session()

_UNIT_TO_NM = {
    "nm": 1.0, "nM": 1.0,
    "um": 1_000.0, "uM": 1_000.0, "µm": 1_000.0, "µM": 1_000.0, "micromolar": 1_000.0,
    "mm": 1_000_000.0, "mM": 1_000_000.0,
    "pm": 0.001, "pM": 0.001,
    "m": 1_000_000_000.0, "M": 1_000_000_000.0,
}


def convert_to_nM(value, unit):
    if value is None or unit is None:
        return None
    key = str(unit).strip()
    factor = _UNIT_TO_NM.get(key) or _UNIT_TO_NM.get(key.lower())
    if factor is None:
        print(f"[WARN] Unrecognized unit '{unit}' -- skipping this measurement rather than guessing.")
        return None
    try:
        nm = float(value) * factor
    except (TypeError, ValueError):
        print(f"[WARN] Malformed numeric value '{value}' -- skipping this measurement.")
        return None
    if nm <= 0:
        print(f"[WARN] Non-positive standardized nM value ({nm}) from value={value} unit={unit} -- skipping.")
        return None
    return nm


def pchembl_to_nM(pchembl_value):
    try:
        molar = 10 ** (-float(pchembl_value))
        return molar * 1e9
    except (TypeError, ValueError):
        return None


# ============================================================
# UniProt mapping -- reuses the primary-name-preference disambiguation
# logic (the fix for the earlier MIF/AMH synonym-collision bug).
# ============================================================
def query_uniprot(gene_symbol, require_reviewed=True):
    reviewed_clause = " AND (reviewed:true)" if require_reviewed else ""
    query = f"(gene_exact:{gene_symbol}) AND (organism_id:9606){reviewed_clause}"
    try:
        r = _session.get(
            UNIPROT_API,
            params={"query": query, "fields": "accession,protein_name,organism_name,gene_names", "format": "json", "size": 5},
            timeout=REQUEST_TIMEOUT,
        )
        r.raise_for_status()
        return r.json().get("results", [])
    except requests.RequestException as e:
        print(f"[ERROR] UniProt query failed for {gene_symbol}: {e}")
        return []


def _primary_gene_name(entry):
    genes = entry.get("genes", [])
    return genes[0].get("geneName", {}).get("value") if genes else None


def _pick_best_uniprot_entry(results, gene_symbol):
    for entry in results:
        if (_primary_gene_name(entry) or "").upper() == gene_symbol.upper():
            return entry, False
    return results[0], True


def map_gene_to_uniprot(requested_gene):
    results = query_uniprot(requested_gene, require_reviewed=True)
    used_unreviewed = False
    if not results:
        results = query_uniprot(requested_gene, require_reviewed=False)
        used_unreviewed = True
    if not results:
        return {"requested_gene": requested_gene, "matched_gene": None, "UniProt_accession": None,
                "mapping_status": "NOT FOUND", "note": "No UniProt entry found for this gene symbol at all."}
    entry, ambiguous = _pick_best_uniprot_entry(results, requested_gene)
    matched_gene = _primary_gene_name(entry)
    status = "MATCHED"
    note = ""
    if len(results) > 1:
        note = (f"{len(results)} entries matched via gene_exact (synonym collision); "
                f"{'used first result, VERIFY MANUALLY' if ambiguous else 'used entry with matching primary gene name'}.")
        if ambiguous:
            status = "AMBIGUOUS"
    if used_unreviewed:
        status = "MATCHED (unreviewed)"
        note = (note + "; " if note else "") + "no reviewed Swiss-Prot entry found, used TrEMBL entry."
    return {"requested_gene": requested_gene, "matched_gene": matched_gene,
            "UniProt_accession": entry.get("primaryAccession"), "mapping_status": status, "note": note}


# ============================================================
# UniProt accession -> ChEMBL single-protein target_chembl_id
# ============================================================
def get_chembl_target_ids(uniprot_accession):
    if not uniprot_accession:
        return []
    try:
        r = _session.get(
            f"{CHEMBL_API}/target.json",
            params={"target_components__accession": uniprot_accession, "target_type": "SINGLE PROTEIN",
                    "format": "json", "limit": 10},
            timeout=REQUEST_TIMEOUT,
        )
        r.raise_for_status()
        targets = r.json().get("targets", [])
        return [t.get("target_chembl_id") for t in targets if t.get("target_chembl_id")]
    except requests.RequestException as e:
        print(f"[ERROR] ChEMBL target lookup failed for {uniprot_accession}: {e}")
        return []


# ============================================================
# ChEMBL activities for a target (Ki/Kd/IC50/EC50, ALL records, paginated)
# ============================================================
def fetch_chembl_activities(target_chembl_id):
    records = []
    url = f"{CHEMBL_API}/activity.json"
    params = {
        "target_chembl_id": target_chembl_id,
        "standard_type__in": ",".join(CHEMBL_ACTIVITY_TYPES),
        "limit": CHEMBL_PAGE_SIZE,
        "format": "json",
    }
    next_url, next_params = url, params
    page_guard = 0
    while next_url and page_guard < 200:
        page_guard += 1
        try:
            r = _session.get(next_url, params=next_params, timeout=REQUEST_TIMEOUT)
            r.raise_for_status()
            data = r.json()
        except requests.RequestException as e:
            print(f"[ERROR] ChEMBL activity fetch failed for {target_chembl_id}: {e}")
            break
        for act in data.get("activities", []):
            records.append({
                "molecule_chembl_id": act.get("molecule_chembl_id"),
                "canonical_smiles": act.get("canonical_smiles"),
                "standard_type": act.get("standard_type"),
                "standard_relation": act.get("standard_relation"),
                "standard_value": act.get("standard_value"),
                "standard_units": act.get("standard_units"),
                "pchembl_value": act.get("pchembl_value"),
                "assay_chembl_id": act.get("assay_chembl_id"),
                "assay_description": act.get("assay_description"),
                "document_chembl_id": act.get("document_chembl_id"),
                "target_chembl_id": target_chembl_id,
            })
        next_path = data.get("page_meta", {}).get("next")
        if next_path:
            next_url = "https://www.ebi.ac.uk" + next_path
            next_params = None
        else:
            next_url = None
        time.sleep(0.1)
    return records


# ============================================================
# Run: map every gene, then pull ChEMBL activities in parallel
# ============================================================
def main():
    print("=" * 70)
    print(f"Mapping {len(PROTEIN_LIST)} proteins to UniProt + ChEMBL targets, pulling activities "
          f"({MAX_WORKERS} parallel workers)...")
    print("=" * 70)

    target_mapping_rows = []
    evidence_rows = []

    def process_protein(category, gene):
        local_evidence = []
        mapping = map_gene_to_uniprot(gene)
        uniprot_acc = mapping["UniProt_accession"]

        chembl_target_ids = get_chembl_target_ids(uniprot_acc) if uniprot_acc else []
        n_chembl_records = 0
        for tcid in chembl_target_ids:
            acts = fetch_chembl_activities(tcid)
            n_chembl_records += len(acts)
            for act in acts:
                value_nm, pchembl_used = None, False
                if act["standard_value"] is not None and act["standard_units"]:
                    value_nm = convert_to_nM(act["standard_value"], act["standard_units"])
                if value_nm is None and act["pchembl_value"]:
                    value_nm = pchembl_to_nM(act["pchembl_value"])
                    pchembl_used = True
                if value_nm is None:
                    continue
                relation = act["standard_relation"] or "="
                local_evidence.append({
                    "Protein_Gene": gene, "Category": category, "UniProt_accession": uniprot_acc,
                    "Source_Database": "ChEMBL", "Source_Compound_ID": act["molecule_chembl_id"],
                    "Source_Target_ID": act["target_chembl_id"], "Raw_SMILES": act["canonical_smiles"],
                    "Activity_Type": act["standard_type"], "Original_Value": act["standard_value"],
                    "Original_Unit": act["standard_units"], "Standard_Value_nM": value_nm, "Relation": relation,
                    "Assay_ID": act["assay_chembl_id"], "Assay_Description": act["assay_description"],
                    "Publication_ID": act["document_chembl_id"], "pChEMBL_conversion_used": pchembl_used,
                })

        mapping_row = {
            "requested_gene": gene, "Category": category, "matched_gene": mapping["matched_gene"],
            "UniProt_accession": uniprot_acc,
            "ChEMBL_target_ID": ";".join(chembl_target_ids) if chembl_target_ids else None,
            "mapping_status": mapping["mapping_status"] if uniprot_acc else "NOT FOUND",
            "note": mapping["note"], "n_ChEMBL_records": n_chembl_records,
        }
        return mapping_row, local_evidence

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
        futures = {executor.submit(process_protein, cat, gene): (cat, gene) for cat, gene in PROTEIN_LIST}
        for i, future in enumerate(as_completed(futures), 1):
            cat, gene = futures[future]
            try:
                mapping_row, local_evidence = future.result()
                target_mapping_rows.append(mapping_row)
                evidence_rows.extend(local_evidence)
                print(f"  [{i}/{len(PROTEIN_LIST)}] {gene:10s} -> {mapping_row['mapping_status']:22s} "
                      f"UniProt={mapping_row['UniProt_accession']}  ChEMBL_records={mapping_row['n_ChEMBL_records']:5d}")
            except Exception as e:
                print(f"  [{i}/{len(PROTEIN_LIST)}] {gene:10s} -> [ERROR] {e}")
                target_mapping_rows.append({"requested_gene": gene, "Category": cat, "matched_gene": None,
                                             "UniProt_accession": None, "ChEMBL_target_ID": None,
                                             "mapping_status": "ERROR", "note": str(e), "n_ChEMBL_records": 0})

    target_mapping_df = pd.DataFrame(target_mapping_rows)
    evidence_df = pd.DataFrame(evidence_rows)

    unmatched = target_mapping_df[target_mapping_df["mapping_status"].isin(["NOT FOUND", "ERROR"])]
    if len(unmatched):
        print(f"\n[UNMATCHED TARGETS] {len(unmatched)} gene(s) could not be resolved:")
        print(unmatched[["requested_gene", "mapping_status", "note"]].to_string(index=False))
    ambiguous = target_mapping_df[target_mapping_df["mapping_status"] == "AMBIGUOUS"]
    if len(ambiguous):
        print(f"\n[AMBIGUOUS TARGETS] {len(ambiguous)} gene(s) -- verify manually:")
        print(ambiguous[["requested_gene", "UniProt_accession", "note"]].to_string(index=False))

    # Flag any gene that mapped fine but still came back with 0 ChEMBL records -- useful for
    # telling "genuinely sparse target" apart from "something went wrong" at a glance.
    zero_chembl = target_mapping_df[(target_mapping_df["mapping_status"].isin(["MATCHED", "MATCHED (unreviewed)"]))
                                     & (target_mapping_df["n_ChEMBL_records"] == 0)]
    if len(zero_chembl):
        print(f"\n[NOTE] {len(zero_chembl)} gene(s) mapped to UniProt fine but got 0 ChEMBL records "
              f"(mapping was NOT the problem for these -- either ChEMBL has no data for this exact target, "
              f"or the request failed silently; check the [ERROR] lines above for these genes):")
        print(zero_chembl[["requested_gene", "UniProt_accession", "ChEMBL_target_ID"]].to_string(index=False))

    target_mapping_df.to_csv(INTERMEDIATE_DIR / "40_target_mapping.csv", index=False)
    evidence_df.to_csv(INTERMEDIATE_DIR / "41_chembl_evidence_raw.csv", index=False)

    print(f"\nSaved intermediate/40_target_mapping.csv ({len(target_mapping_df)} proteins)")
    print(f"Saved intermediate/41_chembl_evidence_raw.csv ({len(evidence_df)} ChEMBL activity records)")
    print("\nNext: run Step 2 (BindingDB) -- it reads 40_target_mapping.csv, so it won't re-query UniProt.")


if __name__ == "__main__":
    main()

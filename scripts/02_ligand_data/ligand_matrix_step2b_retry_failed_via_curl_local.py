#!/usr/bin/env python3
# ============================================================
# LIGAND MATRIX -- STEP 2b: Retry only the currently-FAILED genes, straight via curl
# (TERMINAL VERSION, companion to ligand_matrix_step2_bindingdb_local.py)
#
# Run from the SAME folder as Steps 1/2/3:
#     python3 ligand_matrix_step2b_retry_failed_via_curl_local.py
#
# Reads intermediate/42b_bindingdb_status.csv, finds whichever gene(s) are
# still marked FAILED, and fetches ONLY those directly via curl (skipping
# the slower Python-requests attempts Step 2 tries first) -- the same
# direct-curl approach that worked reliably before. Genes already marked
# OK are never touched or re-fetched, no matter how many times you run
# this or Step 2.
#
# Merges results into the same files Step 2 writes:
#     intermediate/42_bindingdb_evidence_raw.csv
#     intermediate/42b_bindingdb_status.csv
#
# Safe to re-run as many times as you like -- e.g. every 15-30 minutes if
# BindingDB's server is having a bad stretch for a particular target.
# ============================================================

import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

BASE_DIR = Path.cwd()
INTERMEDIATE_DIR = BASE_DIR / "intermediate"

BINDINGDB_API = "https://bindingdb.org/rest/getLigandsByUniprots"
BINDINGDB_CUTOFF_NM = 10_000_000
CURL_MAX_TIME_SECONDS = 120

EVIDENCE_PATH = INTERMEDIATE_DIR / "42_bindingdb_evidence_raw.csv"
STATUS_PATH = INTERMEDIATE_DIR / "42b_bindingdb_status.csv"

import re
_RELATION_PATTERN = re.compile(r"^\s*(<=|>=|<|>|=)?\s*([\-+]?[0-9]*\.?[0-9]+)\s*$")


def parse_relation_value(raw):
    if raw is None:
        return None, None
    m = _RELATION_PATTERN.match(str(raw))
    if not m:
        return None, None
    relation, num = m.group(1), m.group(2)
    try:
        return (relation or "="), float(num)
    except ValueError:
        return None, None


def fetch_via_curl(uniprot_accession):
    url = (f"{BINDINGDB_API}?uniprot={uniprot_accession}&cutoff={BINDINGDB_CUTOFF_NM}"
           f"&response=application/json")
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tmp:
            tmp_path = tmp.name
        result = subprocess.run(
            ["curl", "-sS", "--fail", "--max-time", str(CURL_MAX_TIME_SECONDS), url, "-o", tmp_path],
            capture_output=True, text=True, timeout=CURL_MAX_TIME_SECONDS + 10,
        )
        if result.returncode != 0:
            return [], f"curl failed (exit {result.returncode}): {result.stderr.strip()[:200]}"
        text = Path(tmp_path).read_text()
        if not text.strip():
            return [], "empty response body"
        data = json.loads(text)
        affinities = (data.get("getLindsByUniprotsResponse") or data.get("getLigandsByUniprotsResponse") or {}).get("affinities", [])
        return affinities, None
    except Exception as e:
        return [], f"curl error: {e}"
    finally:
        if tmp_path:
            Path(tmp_path).unlink(missing_ok=True)


def main():
    if not STATUS_PATH.exists():
        print(f"No {STATUS_PATH} found yet -- run Step 2 first so there's a status file to check.")
        return

    target_mapping_df = pd.read_csv(INTERMEDIATE_DIR / "40_target_mapping.csv")
    status_df = pd.read_csv(STATUS_PATH)
    evidence_df = pd.read_csv(EVIDENCE_PATH) if EVIDENCE_PATH.exists() else pd.DataFrame()

    failed_genes = status_df.loc[status_df["status"] == "FAILED", "gene"].tolist()
    if not failed_genes:
        print("No genes currently marked FAILED -- nothing to retry. Run Step 3 whenever you're ready.")
        return

    gene_to_acc_cat = {
        row["requested_gene"]: (row["UniProt_accession"], row["Category"])
        for _, row in target_mapping_df.iterrows()
    }

    print(f"Retrying {len(failed_genes)} currently-FAILED gene(s) via curl (leaving everything else untouched): "
          f"{failed_genes}")

    new_evidence_rows = []
    updated_status_rows = []

    for gene in failed_genes:
        acc, category = gene_to_acc_cat.get(gene, (None, None))
        if not acc or pd.isna(acc):
            print(f"  {gene:10s} -> skipped (no UniProt accession)")
            continue
        affinities, error = fetch_via_curl(acc)
        if error:
            print(f"  {gene:10s} -> still failing: {error}")
            updated_status_rows.append({"gene": gene, "status": "FAILED", "n_records": 0, "last_error": error})
            continue
        n_records = 0
        for a in affinities:
            relation, value = parse_relation_value(a.get("affinity"))
            if value is None:
                continue
            new_evidence_rows.append({
                "Protein_Gene": gene, "Category": category, "UniProt_accession": acc,
                "Source_Database": "BindingDB", "Source_Compound_ID": a.get("monomerid"),
                "Source_Target_ID": a.get("query"), "Raw_SMILES": a.get("smile"),
                "Activity_Type": a.get("affinity_type"), "Original_Value": value, "Original_Unit": "nM",
                "Standard_Value_nM": value, "Relation": relation or "=",
                "Assay_ID": None, "Assay_Description": None,
                "Publication_ID": a.get("pmid") or a.get("doi"), "pChEMBL_conversion_used": False,
            })
            n_records += 1
        updated_status_rows.append({"gene": gene, "status": "OK", "n_records": n_records, "last_error": None})
        print(f"  {gene:10s} -> {n_records} record(s)  [SUCCEEDED via curl]")

    if new_evidence_rows:
        new_evidence_df = pd.DataFrame(new_evidence_rows)
        evidence_df = pd.concat([evidence_df, new_evidence_df], ignore_index=True) if len(evidence_df) else new_evidence_df
        evidence_df.to_csv(EVIDENCE_PATH, index=False)

    if updated_status_rows:
        updated_status_df = pd.DataFrame(updated_status_rows, columns=["gene", "status", "n_records", "last_error"])
        status_df = status_df[~status_df["gene"].isin(updated_status_df["gene"])]
        status_df = pd.concat([status_df, updated_status_df], ignore_index=True)
        status_df.to_csv(STATUS_PATH, index=False)

    n_still_failed = (status_df["status"] == "FAILED").sum()
    if n_still_failed:
        still_failed = status_df.loc[status_df["status"] == "FAILED", "gene"].tolist()
        print(f"\n{n_still_failed} gene(s) still failing: {still_failed}. Just re-run this script again later.")
    else:
        print("\nAll proteins now covered. Next: run Step 3.")


if __name__ == "__main__":
    main()

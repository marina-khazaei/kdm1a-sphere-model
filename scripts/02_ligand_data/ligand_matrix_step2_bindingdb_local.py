#!/usr/bin/env python3
# ============================================================
# LIGAND MATRIX -- STEP 2 of 3: BindingDB activities (TERMINAL VERSION)
#
# One-time setup in Terminal:
#     pip3 install requests pandas
#
# Run from the SAME folder you ran Step 1 in:
#     python3 ligand_matrix_step2_bindingdb_local.py
#
# Reads intermediate/40_target_mapping.csv (from Step 1) and pulls
# BindingDB Ki/Kd/IC50/EC50 records for every mapped protein.
#
# WHY THIS VERSION EXISTS: the Colab version of this step 500-errored
# for 7 of 35 proteins, consistently, no matter how retries/backoff were
# tuned -- but the exact same requests succeeded reliably when run from
# outside Colab (confirmed via a one-off curl test from this machine,
# which got real data for all 7 on the first try). That points at
# Colab's cloud egress specifically, not BindingDB or these requests.
# Running this from your own Terminal sidesteps that entirely.
#
# INCREMENTAL/idempotent, same as the Colab version: tracks per-gene
# OK/FAILED status in intermediate/42b_bindingdb_status.csv. A re-run
# only retries genes that previously failed or haven't been tried yet --
# it won't re-fetch and re-wait through genes that already succeeded.
#
# UPDATE: even from Terminal, the largest-payload targets (multi-MB
# responses -- RIPK1, PARP1, DHODH, etc.) can still come back empty via
# Python's `requests` library specifically, even though a plain `curl`
# to the exact same URL succeeds. So after the normal retries are
# exhausted for a gene, this script falls back to shelling out to curl
# once before giving up -- reusing the exact approach that already
# proved reliable for these targets.
#
# Saves: intermediate/42_bindingdb_evidence_raw.csv
#        intermediate/42b_bindingdb_status.csv (per-gene OK/FAILED tracker)
# Run this AFTER Step 1. Safe to re-run repeatedly.
# ============================================================

import json
import random
import re
import subprocess
import tempfile
import time
from pathlib import Path

import pandas as pd
import requests

BASE_DIR = Path.cwd()
INTERMEDIATE_DIR = BASE_DIR / "intermediate"

BINDINGDB_API = "https://bindingdb.org/rest/getLigandsByUniprots"
BINDINGDB_CUTOFF_NM = 10_000_000  # effectively "no cutoff" -- pull binders AND non-binders
REQUEST_TIMEOUT = 90  # generous -- some targets return large payloads
MAX_RETRIES = 3
BACKOFF_BASE_SECONDS = 4  # backoff sequence: ~4, 8, 16s (plus jitter)
REQUEST_HEADERS = {
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) "
                  "Chrome/124.0.0.0 Safari/537.36",
    "Accept": "application/json",
}

EVIDENCE_PATH = INTERMEDIATE_DIR / "42_bindingdb_evidence_raw.csv"
STATUS_PATH = INTERMEDIATE_DIR / "42b_bindingdb_status.csv"

_RELATION_PATTERN = re.compile(r"^\s*(<=|>=|<|>|=)?\s*([\-+]?[0-9]*\.?[0-9]+)\s*$")


def parse_relation_value(raw):
    """Parses a raw activity string like '150', '>10', '<=0.5' into (relation, float). Defaults
    relation to '=' when no comparison symbol is present. Returns (None, None) if unparseable."""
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


def _parse_affinities_payload(text):
    data = json.loads(text)
    return (data.get("getLindsByUniprotsResponse") or data.get("getLigandsByUniprotsResponse") or {}).get("affinities", [])


def fetch_via_curl_fallback(uniprot_accession):
    """Last-resort fallback: shells out to curl for this one target. Some targets return
    multi-MB payloads, and testing showed curl succeeding on these specific large targets
    more reliably than Python's requests library, even from the same machine/network. Only
    used after the normal requests-based retries above are exhausted."""
    url = (f"{BINDINGDB_API}?uniprot={uniprot_accession}&cutoff={BINDINGDB_CUTOFF_NM}"
           f"&response=application/json")
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tmp:
            tmp_path = tmp.name
        result = subprocess.run(
            ["curl", "-sS", "--fail", "--max-time", "120", url, "-o", tmp_path],
            capture_output=True, text=True, timeout=130,
        )
        if result.returncode != 0:
            return [], f"curl fallback failed (exit {result.returncode}): {result.stderr.strip()[:200]}"
        text = Path(tmp_path).read_text()
        if not text.strip():
            return [], "curl fallback: empty response body"
        return _parse_affinities_payload(text), None
    except Exception as e:
        return [], f"curl fallback error: {e}"
    finally:
        if tmp_path:
            Path(tmp_path).unlink(missing_ok=True)


def fetch_bindingdb_activities(uniprot_accession):
    """Fetch BindingDB affinities for one UniProt accession, with retries + exponential backoff,
    then a curl fallback (see fetch_via_curl_fallback) if those are all exhausted."""
    last_error = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            r = requests.get(
                BINDINGDB_API,
                params={"uniprot": uniprot_accession, "cutoff": BINDINGDB_CUTOFF_NM, "response": "application/json"},
                headers=REQUEST_HEADERS,
                timeout=REQUEST_TIMEOUT,
            )
            r.raise_for_status()
            if not r.text.strip():
                last_error = "empty response body"
                wait = BACKOFF_BASE_SECONDS * (2 ** (attempt - 1)) + random.uniform(0, 3)
                time.sleep(wait)
                continue
            data = r.json()
            affinities = (data.get("getLindsByUniprotsResponse") or data.get("getLigandsByUniprotsResponse") or {}).get("affinities", [])
            return affinities, None
        except Exception as e:
            last_error = str(e)
            if attempt < MAX_RETRIES:
                wait = BACKOFF_BASE_SECONDS * (2 ** (attempt - 1)) + random.uniform(0, 3)
                print(f"    attempt {attempt}/{MAX_RETRIES} failed ({last_error}), retrying in {wait:.0f}s...")
                time.sleep(wait)

    print(f"    requests-based attempts exhausted, trying curl fallback...")
    affinities, curl_error = fetch_via_curl_fallback(uniprot_accession)
    if curl_error is None:
        return affinities, None
    return [], f"{last_error}; curl fallback also failed: {curl_error}"


def main():
    target_mapping_df = pd.read_csv(INTERMEDIATE_DIR / "40_target_mapping.csv")

    # ---- Load any prior progress so this script can be safely re-run ----
    if EVIDENCE_PATH.exists() and STATUS_PATH.exists():
        prior_evidence_df = pd.read_csv(EVIDENCE_PATH)
        prior_status_df = pd.read_csv(STATUS_PATH)
        already_ok_genes = set(prior_status_df.loc[prior_status_df["status"] == "OK", "gene"])
        print(f"Found prior progress: {len(already_ok_genes)}/{len(target_mapping_df)} gene(s) already succeeded "
              f"-- only retrying the rest.")
    else:
        prior_evidence_df = pd.DataFrame()
        prior_status_df = pd.DataFrame(columns=["gene", "status", "n_records", "last_error"])
        already_ok_genes = set()

    genes_to_fetch = [g for g in target_mapping_df["requested_gene"] if g not in already_ok_genes]
    print("=" * 70)
    print(f"Pulling BindingDB activities for {len(genes_to_fetch)}/{len(target_mapping_df)} protein(s) "
          f"(sequential, with retries)...")
    print("=" * 70)

    new_evidence_rows = []
    new_status_rows = []

    for _, row in target_mapping_df.iterrows():
        gene, category, uniprot_acc = row["requested_gene"], row["Category"], row["UniProt_accession"]
        if gene in already_ok_genes:
            continue

        if pd.isna(uniprot_acc) or not uniprot_acc:
            print(f"  {gene:10s} -> skipped (no UniProt accession from Step 1)")
            new_status_rows.append({"gene": gene, "status": "OK", "n_records": 0, "last_error": "no UniProt accession"})
            continue

        affinities, error = fetch_bindingdb_activities(uniprot_acc)
        if error and not affinities:
            print(f"  {gene:10s} -> [FAILED after {MAX_RETRIES} attempts] {error}")
            new_status_rows.append({"gene": gene, "status": "FAILED", "n_records": 0, "last_error": error})
            continue

        n_records = 0
        for a in affinities:
            relation, value = parse_relation_value(a.get("affinity"))
            if value is None:
                continue
            new_evidence_rows.append({
                "Protein_Gene": gene, "Category": category, "UniProt_accession": uniprot_acc,
                "Source_Database": "BindingDB", "Source_Compound_ID": a.get("monomerid"),
                "Source_Target_ID": a.get("query"), "Raw_SMILES": a.get("smile"),
                "Activity_Type": a.get("affinity_type"), "Original_Value": value, "Original_Unit": "nM",
                "Standard_Value_nM": value, "Relation": relation or "=",
                "Assay_ID": None, "Assay_Description": None,
                "Publication_ID": a.get("pmid") or a.get("doi"), "pChEMBL_conversion_used": False,
            })
            n_records += 1
        new_status_rows.append({"gene": gene, "status": "OK", "n_records": n_records, "last_error": None})
        print(f"  {gene:10s} -> {n_records} record(s)  [SUCCEEDED]")
        time.sleep(0.5)  # polite pacing between proteins

    new_evidence_df = pd.DataFrame(new_evidence_rows)
    evidence_df = pd.concat([prior_evidence_df, new_evidence_df], ignore_index=True) if len(prior_evidence_df) else new_evidence_df

    new_status_df = pd.DataFrame(new_status_rows, columns=["gene", "status", "n_records", "last_error"])
    if len(prior_status_df):
        prior_status_df = prior_status_df[~prior_status_df["gene"].isin(new_status_df["gene"])]
        status_df = pd.concat([prior_status_df, new_status_df], ignore_index=True)
    else:
        status_df = new_status_df

    evidence_df.to_csv(EVIDENCE_PATH, index=False)
    status_df.to_csv(STATUS_PATH, index=False)

    n_ok = (status_df["status"] == "OK").sum()
    n_failed = (status_df["status"] == "FAILED").sum()
    print(f"\nSaved intermediate/42_bindingdb_evidence_raw.csv ({len(evidence_df)} total BindingDB activity records)")
    print(f"Saved intermediate/42b_bindingdb_status.csv -- {n_ok}/{len(target_mapping_df)} gene(s) OK, {n_failed} still FAILED")

    if n_failed:
        failed_genes = status_df.loc[status_df["status"] == "FAILED", "gene"].tolist()
        print(f"\n[ACTION NEEDED] {n_failed} protein(s) still failing: {failed_genes}")
        print("Just re-run this same script -- it will only retry these, and leave everything else alone.")
    else:
        zero_genes = status_df.loc[(status_df["status"] == "OK") & (status_df["n_records"] == 0)
                                    & (status_df["last_error"].isna()), "gene"].tolist()
        if zero_genes:
            print(f"\n[NOTE] {len(zero_genes)} protein(s) succeeded but genuinely have 0 BindingDB records "
                  f"(no error, just no data for that target): {zero_genes}")
        print("\nAll proteins resolved. Next: run Step 3 to merge with ChEMBL, standardize structures, classify, and export.")


if __name__ == "__main__":
    main()

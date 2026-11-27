#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- GAP-FILL STEP 1 of 2: fetch new evidence
#
# One-time setup in Terminal:
#     pip3 install requests pandas
#
# Run from your KDM1A_compartment_analysis folder (same folder that
# already has KDM1A_ligand_binding_matrix.xlsx in it):
#     cd "/path/to/KDM1A_compartment_analysis"
#     python3 kdm1a_gapfill_step1_fetch_local.py
#
# WHAT THIS DOES
# ---------------
# The original KDM1A_ligand_binding_matrix.xlsx (237 protein columns)
# was built by:
#   - resolving each protein's UniProt accession to a ChEMBL SINGLE
#     PROTEIN target and pulling its binding-assay (assay_type=="B")
#     activities, and
#   - separately querying BindingDB directly by UniProt accession.
#
# Two gaps were found by inspecting the actual matrix + the notebook
# that built it (KDM1A_strict_primary_sphere.ipynb, cell 27):
#
#   1. KDM1A ITSELF was never a column -- it was only ever the bait
#      protein, so ligands were never scored against KDM1A directly.
#   2. 119 of the 237 proteins NEVER got a BindingDB query at all
#      (107 of them because no ChEMBL SINGLE PROTEIN target could be
#      resolved, so the pipeline had nothing to loop over -- but
#      BindingDB doesn't need a ChEMBL target ID, it takes the UniProt
#      accession directly, so this was a fixable gap, not a real
#      absence of data).
#
# This script fixes both: it fetches ChEMBL binding-assay data for
# KDM1A (a well-studied target -- tranylcypromine derivatives,
# ORY-1001, GSK2879552, etc. are all in ChEMBL), and fetches BindingDB
# data for KDM1A + all 119 gap proteins.
#
# CLASSIFICATION -- kept IDENTICAL to the original pipeline (this is
# important: mixing in a different rule would make old and new data
# incomparable). Verified directly from the notebook, NOT assumed:
#   ChEMBL:    NEGATIVE only if activity_comment contains explicit
#              wording ("not active", "inactive", "no binding",
#              "non-binder", "not a binder", "no inhibition",
#              "negative"). POSITIVE if pchembl_value present, OR a
#              numeric standard_value is present with no QC flag and
#              no negative wording, OR "active" appears in the comment
#              (and not "not active"/"inactive"). AMBIGUOUS otherwise.
#              NOTE: there is no numeric potency cutoff here -- ANY
#              reported numeric value (even a weak one) counts as
#              POSITIVE unless explicitly flagged. This is why 0s are
#              rare in this matrix: they only come from explicit
#              curator text, never from a high IC50/Ki number alone.
#   BindingDB: POSITIVE if relation is "=" or "<" (a clean or
#              better-than-measured affinity). A ">" bound (e.g.
#              "Ki > 50000 nM") is AMBIGUOUS, not negative -- it only
#              means the true value wasn't reached in that assay's
#              range. BindingDB has no "does not bind" field, so it
#              can NEVER produce a 0 in the final matrix -- that's a
#              limitation of the source data, not this script.
#
# Because of that asymmetry: this gap-fill run will mostly add NEW
# POSITIVE coverage for previously-empty proteins (from BindingDB) and
# some new positive/negative KDM1A data (from ChEMBL). It will NOT by
# itself meaningfully grow the non-binder (0) count, since BindingDB
# structurally cannot contribute one and re-querying ChEMBL for
# already-covered proteins won't surface new curator text that wasn't
# there before. If you want a real increase in true negatives, that
# needs a new data source (e.g. PubChem BioAssay, which reports
# explicit Active/Inactive HTS calls) -- ask if you want that built
# next.
#
# Saves (all in a new gapfill_intermediate/ subfolder so nothing here
# can collide with or overwrite the original pipeline's files):
#   gapfill_intermediate/kdm1a_chembl_evidence.csv
#   gapfill_intermediate/gapfill_bindingdb_evidence.csv
#   gapfill_intermediate/gapfill_bindingdb_status.csv  (per-gene OK/FAILED tracker)
#
# Safe to re-run -- BindingDB fetching is incremental/idempotent (only
# retries genes that previously failed), same pattern as the original
# pipeline's Step 2.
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
OUT_DIR = BASE_DIR / "gapfill_intermediate"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
BINDINGDB_BASE = "https://bindingdb.org/rest/getLigandsByUniprots"
BINDINGDB_CUTOFF = 10_000_000  # nM -- effectively unfiltered, matches the original pipeline
CHEMBL_MAX_PAGES = 5            # matches the original pipeline's cap (1000 records/page)
REQUEST_TIMEOUT = 90
MAX_RETRIES = 3
BACKOFF_BASE_SECONDS = 4
REQUEST_HEADERS = {
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) "
                  "Chrome/124.0.0.0 Safari/537.36",
    "Accept": "application/json",
}

KDM1A_GENE = "KDM1A"
KDM1A_UNIPROT = "O60341"

# The 119 proteins that never got a BindingDB query in the original run
GAP_TARGETS = [
    ("RNF113A", "O15541"), ("TNPO2", "O14787"), ("SAP30", "O75446"), ("ZNF217", "O75362"),
    ("MTA2", "O94776"), ("RIGI", "O95786"), ("MBD3", "O95983"), ("TAF6", "P49848"),
    ("ZMYM3", "Q14202"), ("GSE1", "Q14687"), ("RNF135", "Q8IUD6"), ("RREB1", "Q92766"),
    ("SLC4A1AP", "Q9BWU0"), ("CPSF2", "Q9P2I0"), ("HMG20B", "Q9P0W2"), ("HMG20A", "Q9NP66"),
    ("ZMYM2", "Q9UBW7"), ("ANKRD28", "O15084"), ("GEMIN2", "O14893"), ("TBL1X", "O60907"),
    ("RNF40", "O75150"), ("ANKRD17", "O75179"), ("SIN3B", "O75182"), ("E2F6", "O75461"),
    ("TADA2A", "O75478"), ("UBR5", "O95071"), ("HSPA1B", "P0DMV9"), ("HIVEP1", "P15822"),
    ("ZNF8", "P17098"), ("CRK", "P46108"), ("PXN", "P49023"), ("DRG2", "P55039"),
    ("NUP107", "P57740"), ("TMF1", "P82094"), ("FAM193A", "P78312"), ("DST", "Q03001"),
    ("ELP6", "Q0PNE2"), ("TP53BP2", "Q13625"), ("CKAP5", "Q14008"), ("PPFIA1", "Q13136"),
    ("NPAT", "Q14207"), ("GOLGB1", "Q14789"), ("TNIP1", "Q15025"), ("RABEP1", "Q15276"),
    ("PYCR3", "Q53H96"), ("BRMS1L", "Q5PSV4"), ("BCORL1", "Q5H9F3"), ("ZNF318", "Q5VUA4"),
    ("BEND3", "Q5T5X7"), ("DENND4C", "Q5VZ89"), ("OBI1", "Q5W0B1"), ("TTC27", "Q6P3X3"),
    ("SAMD1", "Q6SPF0"), ("TPGS1", "Q6ZTW0"), ("ZFYVE16", "Q7Z3T8"), ("HAUS6", "Q7Z4H7"),
    ("ZBTB33", "Q86T24"), ("ZFHX4", "Q86UP3"), ("PALB2", "Q86YC2"), ("ERC1", "Q8IUD2"),
    ("GCC2", "Q8IWJ2"), ("ANKHD1", "Q8IWZ3"), ("NELFCD", "Q8IXH7"), ("XRN1", "Q8IZH2"),
    ("ZZZ3", "Q8IYH5"), ("SPICE1", "Q8N0Z3"), ("TEX9", "Q8N6V9"), ("ASCC3", "Q8N3C0"),
    ("EHBP1", "Q8NDI1"), ("TNRC6A", "Q8NDV7"), ("GOLGA5", "Q8TBA6"), ("ZNF507", "Q8TCN5"),
    ("CHD6", "Q8TD26"), ("RB1CC1", "Q8TDY2"), ("RAPGEF6", "Q8TEU7"), ("ZNF592", "Q92610"),
    ("MRTFA", "Q969V6"), ("TTC28", "Q96AY4"), ("ATG2B", "Q96BY7"), ("S100PBP", "Q96BU1"),
    ("GPRASP2", "Q96D09"), ("PHF21A", "Q96BD5"), ("IFT74", "Q96LB3"), ("DOCK7", "Q96N67"),
    ("PHF12", "Q96QT6"), ("MCCC1", "Q96RQ3"), ("RUFY1", "Q96T51"), ("RBBP8", "Q99708"),
    ("NUP88", "Q99567"), ("TANGO6", "Q9C0B7"), ("KIAA1671", "Q9BY89"), ("CEP44", "Q9C0F1"),
    ("CSTF2T", "Q9H0L4"), ("RAB3GAP2", "Q9H2M9"), ("UNC45A", "Q9H3U1"), ("ANAPC1", "Q9H1A4"),
    ("CSTPP1", "Q9H6J7"), ("RPAP3", "Q9H6T3"), ("WDCP", "Q9H6R7"), ("FBRS", "Q9HAH7"),
    ("KAT14", "Q9H8E8"), ("PLEKHA5", "Q9HAU0"), ("ZDBF2", "Q9HCK1"), ("DCP1A", "Q9NPI6"),
    ("BIRC6", "Q9NR09"), ("EIF4ENIF1", "Q9NRA8"), ("WWOX", "Q9NZC7"), ("RAI14", "Q9P0K7"),
    ("ANKFY1", "Q9P2R3"), ("TASOR", "Q9UK61"), ("MRTFB", "Q9ULH7"), ("ZMIZ1", "Q9ULJ6"),
    ("CEP131", "Q9UPN4"), ("TNRC6B", "Q9UPQ9"), ("ICE1", "Q9Y2F5"), ("EPB41L3", "Q9Y2J2"),
    ("ZBTB1", "Q9Y2K1"), ("RABGAP1", "Q9Y3P9"), ("CD2AP", "Q9Y5K6"),
]

_session = requests.Session()

CHEMBL_NEGATIVE_TERMS = ("not active", "inactive", "no binding", "non-binder", "not a binder",
                          "no inhibition", "negative")


def classify_chembl_activity(rec):
    comment = (rec.get("activity_comment") or "").strip().lower()
    if any(term in comment for term in CHEMBL_NEGATIVE_TERMS):
        return "negative"
    if rec.get("data_validity_comment"):
        return "ambiguous"
    if rec.get("pchembl_value") not in (None, ""):
        return "positive"
    if rec.get("standard_value") not in (None, ""):
        return "positive"
    if "active" in comment:
        return "positive"
    return "ambiguous"


def classify_bindingdb_affinity(raw_affinity):
    s = (raw_affinity or "").strip()
    if not s:
        return "ambiguous", None, "="
    relation = "="
    if s.startswith(">"):
        relation, s = ">", s[1:]
    elif s.startswith("<"):
        relation, s = "<", s[1:]
    try:
        value = float(s)
    except ValueError:
        return "ambiguous", None, relation
    if relation == ">":
        return "ambiguous", value, relation
    return "positive", value, relation


# ---- ChEMBL: resolve KDM1A's SINGLE PROTEIN target, then fetch binding-assay activities ----
def resolve_chembl_target(uniprot_accession):
    try:
        r = _session.get(f"{CHEMBL_BASE}/target.json",
                          params={"target_components__accession": uniprot_accession,
                                   "target_type": "SINGLE PROTEIN", "format": "json", "limit": 10},
                          timeout=REQUEST_TIMEOUT)
        r.raise_for_status()
        targets = r.json().get("targets", [])
        if not targets:
            return None, None
        return targets[0].get("target_chembl_id"), targets[0].get("pref_name")
    except requests.RequestException as e:
        print(f"[ERROR] ChEMBL target resolution failed for {uniprot_accession}: {e}")
        return None, None


def fetch_chembl_activities(target_chembl_id):
    records, url, params, page = [], f"{CHEMBL_BASE}/activity.json", \
        {"target_chembl_id": target_chembl_id, "assay_type": "B", "limit": 1000}, 0
    while url and page < CHEMBL_MAX_PAGES:
        try:
            r = _session.get(url, params=params if page == 0 else None, timeout=REQUEST_TIMEOUT)
            r.raise_for_status()
            data = r.json()
        except requests.RequestException as e:
            print(f"[ERROR] ChEMBL activity fetch failed for {target_chembl_id}: {e}")
            break
        records.extend(data.get("activities", []))
        next_path = data.get("page_meta", {}).get("next")
        url = f"https://www.ebi.ac.uk{next_path}" if next_path else None
        params = None
        page += 1
        time.sleep(0.1)
    if url is not None and page >= CHEMBL_MAX_PAGES:
        print(f"  [capped] {target_chembl_id}: stopped after {CHEMBL_MAX_PAGES * 1000} records, more may exist")
    return records


def fetch_kdm1a_chembl():
    print("=" * 70)
    print("Resolving KDM1A's ChEMBL SINGLE PROTEIN target...")
    target_id, target_name = resolve_chembl_target(KDM1A_UNIPROT)
    if not target_id:
        print("  No ChEMBL SINGLE PROTEIN target found for KDM1A -- skipping ChEMBL fetch.")
        return [], (None, None)
    print(f"  Resolved: {target_id} ({target_name})")
    print(f"  Fetching binding-assay (assay_type=B) activities...")
    acts = fetch_chembl_activities(target_id)
    rows = []
    for rec in acts:
        vote = classify_chembl_activity(rec)
        rows.append({
            "Protein_gene": KDM1A_GENE, "UniProt_ID": KDM1A_UNIPROT, "Source": "ChEMBL",
            "Ligand_ChEMBL_ID": rec.get("molecule_chembl_id"), "Ligand_BindingDB_ID": None,
            "Raw_SMILES": rec.get("canonical_smiles"), "Standard_type": rec.get("standard_type"),
            "Standard_relation": rec.get("standard_relation"), "Standard_value": rec.get("standard_value"),
            "Standard_units": rec.get("standard_units"), "Activity_comment": rec.get("activity_comment"),
            "Data_validity_comment": rec.get("data_validity_comment"), "Assay_chembl_id": rec.get("assay_chembl_id"),
            "Document_chembl_id": rec.get("document_chembl_id"), "Vote": vote,
        })
    print(f"  {len(rows)} ChEMBL binding-assay record(s) for KDM1A.")
    if rows:
        vc = pd.Series([r["Vote"] for r in rows]).value_counts()
        print(f"  Vote breakdown: {vc.to_dict()}")
    return rows, (target_id, target_name)


# ---- BindingDB: same fetch logic (+ curl fallback) as the original pipeline's Step 2 ----
def fetch_via_curl_fallback(uniprot_accession):
    url = f"{BINDINGDB_BASE}?uniprot={uniprot_accession}&cutoff={BINDINGDB_CUTOFF}&response=application/json"
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tmp:
            tmp_path = tmp.name
        result = subprocess.run(["curl", "-sS", "--fail", "--max-time", "120", url, "-o", tmp_path],
                                 capture_output=True, text=True, timeout=130)
        if result.returncode != 0:
            return [], f"curl fallback failed (exit {result.returncode}): {result.stderr.strip()[:200]}"
        text = Path(tmp_path).read_text()
        if not text.strip():
            return [], "curl fallback: empty response body"
        data = json.loads(text)
        return (data.get("getLindsByUniprotsResponse") or data.get("getLigandsByUniprotsResponse") or {}).get("affinities", []), None
    except Exception as e:
        return [], f"curl fallback error: {e}"
    finally:
        if tmp_path:
            Path(tmp_path).unlink(missing_ok=True)


def fetch_bindingdb_for_uniprot(accession):
    last_error = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            r = requests.get(BINDINGDB_BASE,
                              params={"uniprot": accession, "cutoff": BINDINGDB_CUTOFF, "response": "application/json"},
                              headers=REQUEST_HEADERS, timeout=REQUEST_TIMEOUT)
            r.raise_for_status()
            if not r.text.strip():
                last_error = "empty response body"
                time.sleep(BACKOFF_BASE_SECONDS * (2 ** (attempt - 1)) + random.uniform(0, 3))
                continue
            data = r.json()
            return (data.get("getLindsByUniprotsResponse") or data.get("getLigandsByUniprotsResponse") or {}).get("affinities", []), None
        except Exception as e:
            last_error = str(e)
            if attempt < MAX_RETRIES:
                wait = BACKOFF_BASE_SECONDS * (2 ** (attempt - 1)) + random.uniform(0, 3)
                print(f"    attempt {attempt}/{MAX_RETRIES} failed ({last_error}), retrying in {wait:.0f}s...")
                time.sleep(wait)
    affinities, curl_error = fetch_via_curl_fallback(accession)
    if curl_error is None:
        return affinities, None
    return [], f"{last_error}; curl fallback also failed: {curl_error}"


def main():
    all_targets = [(KDM1A_GENE, KDM1A_UNIPROT)] + GAP_TARGETS

    evidence_path = OUT_DIR / "gapfill_bindingdb_evidence.csv"
    status_path = OUT_DIR / "gapfill_bindingdb_status.csv"

    if evidence_path.exists() and status_path.exists():
        prior_evidence_df = pd.read_csv(evidence_path)
        prior_status_df = pd.read_csv(status_path)
        already_ok = set(prior_status_df.loc[prior_status_df["status"] == "OK", "gene"])
        print(f"Found prior progress: {len(already_ok)}/{len(all_targets)} gene(s) already done -- only retrying the rest.")
    else:
        prior_evidence_df = pd.DataFrame()
        prior_status_df = pd.DataFrame(columns=["gene", "status", "n_records", "last_error"])
        already_ok = set()

    print("=" * 70)
    print(f"BindingDB: fetching {len([g for g,_ in all_targets if g not in already_ok])}/{len(all_targets)} protein(s) "
          f"(KDM1A + 119 gap-fill targets)...")
    print("=" * 70)

    new_rows, new_status_rows = [], []
    for gene, acc in all_targets:
        if gene in already_ok:
            continue
        affinities, error = fetch_bindingdb_for_uniprot(acc)
        if error and not affinities:
            print(f"  {gene:12s} -> [FAILED] {error}")
            new_status_rows.append({"gene": gene, "status": "FAILED", "n_records": 0, "last_error": error})
            continue
        n_pos = n_amb = 0
        for rec in affinities:
            vote, value, relation = classify_bindingdb_affinity(rec.get("affinity"))
            if vote == "positive":
                n_pos += 1
            else:
                n_amb += 1
            new_rows.append({
                "Protein_gene": gene, "UniProt_ID": acc, "Source": "BindingDB",
                "Ligand_ChEMBL_ID": None, "Ligand_BindingDB_ID": rec.get("monomerid"),
                "Raw_SMILES": rec.get("smile"), "Standard_type": rec.get("affinity_type"),
                "Standard_relation": relation, "Standard_value": value, "Standard_units": "nM",
                "Activity_comment": None, "Data_validity_comment": None,
                "Assay_chembl_id": None, "Document_chembl_id": rec.get("doi") or rec.get("pmid"),
                "Vote": vote,
            })
        new_status_rows.append({"gene": gene, "status": "OK", "n_records": len(affinities), "last_error": None})
        print(f"  {gene:12s} -> {len(affinities)} record(s)  (positive={n_pos}, ambiguous={n_amb})  [OK]")
        time.sleep(0.3)

    new_evidence_df = pd.DataFrame(new_rows)
    evidence_df = pd.concat([prior_evidence_df, new_evidence_df], ignore_index=True) if len(prior_evidence_df) else new_evidence_df
    new_status_df = pd.DataFrame(new_status_rows, columns=["gene", "status", "n_records", "last_error"])
    if len(prior_status_df):
        prior_status_df = prior_status_df[~prior_status_df["gene"].isin(new_status_df["gene"])]
        status_df = pd.concat([prior_status_df, new_status_df], ignore_index=True)
    else:
        status_df = new_status_df

    evidence_df.to_csv(evidence_path, index=False)
    status_df.to_csv(status_path, index=False)

    n_ok = (status_df["status"] == "OK").sum()
    n_failed = (status_df["status"] == "FAILED").sum()
    print(f"\nSaved gapfill_intermediate/gapfill_bindingdb_evidence.csv ({len(evidence_df)} total records)")
    print(f"{n_ok}/{len(all_targets)} gene(s) OK, {n_failed} still FAILED")
    if n_failed:
        print(f"[ACTION NEEDED] Just re-run this script -- it only retries FAILED genes: "
              f"{status_df.loc[status_df['status']=='FAILED','gene'].tolist()}")

    # ---- ChEMBL: KDM1A only ----
    kdm1a_rows, (kdm1a_target_id, kdm1a_target_name) = fetch_kdm1a_chembl()
    kdm1a_df = pd.DataFrame(kdm1a_rows)
    kdm1a_df.to_csv(OUT_DIR / "kdm1a_chembl_evidence.csv", index=False)
    with open(OUT_DIR / "kdm1a_chembl_target_resolution.txt", "w") as f:
        f.write(f"{kdm1a_target_id or 'Not available'}\t{kdm1a_target_name or 'No ChEMBL SINGLE PROTEIN human target found'}\n")
    print(f"Saved gapfill_intermediate/kdm1a_chembl_evidence.csv ({len(kdm1a_df)} records)")

    if n_failed == 0:
        print("\nAll fetches complete. Next: run kdm1a_gapfill_step2_merge_into_v2_local.py")
    else:
        print("\nRe-run this script until 0 FAILED, then run kdm1a_gapfill_step2_merge_into_v2_local.py")


if __name__ == "__main__":
    main()

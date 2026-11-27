# ============================================================
# LIGAND MATRIX -- STEP 2c: Import BindingDB JSON pulled via terminal curl
#
# Companion to the fetch_bindingdb_7_stuck.sh script -- run that in your Mac's
# Terminal first (it hits the exact same BindingDB REST endpoint Step 2 uses, but
# from your home network instead of Colab's, which is where the 500 errors were
# coming from). Then upload the resulting .json files into this Drive folder:
#     KDM1A_compartment/strict_primary_sphere/intermediate/manual_bindingdb_json/
# (any way you like -- drag into Drive's web UI, or save there directly if you
# have Google Drive for Desktop syncing your Mac). Then run this cell.
#
# This reads every .json in that folder, matches each one to a protein by the
# UniProt accession embedded in its filename (the curl script names files
# GENE_ACCESSION.json, e.g. PARP1_P09874.json), and merges the affinities into
# the same files Step 2 writes: intermediate/42_bindingdb_evidence_raw.csv and
# intermediate/42b_bindingdb_status.csv (marks covered genes OK). Safe to re-run.
#
# Run this AFTER Step 1. Run instead of (or alongside) Step 2 for whichever
# proteins you pull this way, then run Step 3 as usual.
# ============================================================
# Colab magic removed; dependency is declared in environment.yml
# !pip -q install pandas

import json
import re
from pathlib import Path

import pandas as pd

from google.colab import drive
drive.mount('/content/drive', force_remount=False)

BASE_DIR = Path("/content/drive/MyDrive/KDM1A_compartment/strict_primary_sphere")
INTERMEDIATE_DIR = BASE_DIR / "intermediate"
JSON_DIR = INTERMEDIATE_DIR / "manual_bindingdb_json"
JSON_DIR.mkdir(parents=True, exist_ok=True)

EVIDENCE_PATH = INTERMEDIATE_DIR / "42_bindingdb_evidence_raw.csv"
STATUS_PATH = INTERMEDIATE_DIR / "42b_bindingdb_status.csv"

target_mapping_df = pd.read_csv(INTERMEDIATE_DIR / "40_target_mapping.csv")
known_accessions = set(target_mapping_df["UniProt_accession"].dropna())
accession_to_gene = {
    row["UniProt_accession"]: (row["requested_gene"], row["Category"])
    for _, row in target_mapping_df.iterrows() if pd.notna(row["UniProt_accession"])
}

if EVIDENCE_PATH.exists() and STATUS_PATH.exists():
    prior_evidence_df = pd.read_csv(EVIDENCE_PATH)
    prior_status_df = pd.read_csv(STATUS_PATH)
else:
    prior_evidence_df = pd.DataFrame()
    prior_status_df = pd.DataFrame(columns=["gene", "status", "n_records", "last_error"])

json_files = sorted(JSON_DIR.glob("*.json"))
print(f"Found {len(json_files)} manually downloaded JSON file(s) in {JSON_DIR}")

_ACCESSION_IN_FILENAME = re.compile(r"([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9])")
_RELATION_PATTERN = re.compile(r"^\s*(<=|>=|<|>|=)?\s*([\-+]?[0-9]*\.?[0-9]+)\s*$")


def parse_relation_value(raw):
    """Same parser Step 2 uses: '150' -> ('=', 150.0), '>10000' -> ('>', 10000.0),
    unparseable/blank -> (None, None)."""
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


new_evidence_rows = []
genes_covered = {}  # gene -> n_records seen across all manual files
unresolved_files = []

for json_path in json_files:
    m = _ACCESSION_IN_FILENAME.search(json_path.stem.upper())
    acc = m.group(1) if m else None
    if acc is None or acc not in known_accessions:
        unresolved_files.append(json_path.name)
        continue
    gene, category = accession_to_gene[acc]

    try:
        data = json.loads(json_path.read_text())
    except Exception as e:
        print(f"  [SKIPPED] {json_path.name}: could not parse JSON ({e})")
        continue

    affinities = (data.get("getLindsByUniprotsResponse")
                  or data.get("getLigandsByUniprotsResponse") or {}).get("affinities", [])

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
    genes_covered[gene] = genes_covered.get(gene, 0) + n_records
    print(f"  {json_path.name} -> matched {gene} ({acc}), {n_records} record(s)")

if unresolved_files:
    print(f"\n[NOTE] Couldn't match {len(unresolved_files)} file(s) to a known protein by filename -- "
          f"make sure filenames contain the UniProt accession (as the curl script names them): {unresolved_files}")

if not genes_covered:
    print("\nNo usable records found -- check that you ran the curl script and uploaded its .json files to "
          f"{JSON_DIR}, then re-run this cell.")
else:
    new_evidence_df = pd.DataFrame(new_evidence_rows)
    evidence_df = pd.concat([prior_evidence_df, new_evidence_df], ignore_index=True) if len(prior_evidence_df) else new_evidence_df

    new_status_rows = [{"gene": g, "status": "OK", "n_records": n, "last_error": None} for g, n in genes_covered.items()]
    new_status_df = pd.DataFrame(new_status_rows, columns=["gene", "status", "n_records", "last_error"])
    if len(prior_status_df):
        prior_status_df = prior_status_df[~prior_status_df["gene"].isin(new_status_df["gene"])]
        status_df = pd.concat([prior_status_df, new_status_df], ignore_index=True)
    else:
        status_df = new_status_df

    evidence_df.to_csv(EVIDENCE_PATH, index=False)
    status_df.to_csv(STATUS_PATH, index=False)

    print(f"\nMerged manual data for {len(genes_covered)} protein(s): {sorted(genes_covered.keys())}")
    print(f"Saved intermediate/42_bindingdb_evidence_raw.csv ({len(evidence_df)} total BindingDB activity records)")
    print(f"Saved intermediate/42b_bindingdb_status.csv -- these genes are now marked OK")

    n_failed = (status_df["status"] == "FAILED").sum()
    if n_failed:
        still_failed = status_df.loc[status_df["status"] == "FAILED", "gene"].tolist()
        print(f"\n{n_failed} protein(s) still not covered: {still_failed}.")
    else:
        print("\nAll 35 proteins now have BindingDB coverage. Next: run Step 3.")

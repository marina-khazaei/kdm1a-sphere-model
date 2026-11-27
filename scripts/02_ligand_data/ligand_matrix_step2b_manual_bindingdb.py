# ============================================================
# LIGAND MATRIX -- STEP 2b: Manual BindingDB import (fallback for stuck proteins)
#
# For proteins where BindingDB's public API keeps returning a bare 500 error from
# Colab specifically -- confirmed the SAME data is reachable fetching by hand from
# a browser -- you can pull their data manually from bindingdb.org and this cell
# folds it into the pipeline exactly like Step 2 would have.
#
# HOW TO GET THE FILES (repeat for each stuck protein: RIPK3/Q9Y572,
# TNFRSF1A/P19438, GPX4/P36969, MIF/P14174, DHODH/Q02127, RIPK1/Q13546,
# PARP1/P09874):
#   1. Go to https://www.bindingdb.org/rwd/bind/ByUniProtids.jsp?anchor=P
#      (use the anchor letter matching the first letter of the accession -- P for
#      P09874/P19438/P36969/P14174, Q for Q02127/Q13546/Q9Y572)
#   2. Use Ctrl+F / Cmd+F in your browser and search for the accession itself,
#      e.g. P09874 -- the anchor just jumps you near the right spot, the page is
#      one long alphabetical list so search is the reliable way to land on it
#   3. On that row, click the "TSV" download link
#   4. Save the downloaded .tsv file into this folder in your Drive (create it if
#      it doesn't exist yet -- any filenames are fine):
#         KDM1A_compartment/strict_primary_sphere/intermediate/manual_bindingdb/
#
# You don't need to grab all 7 in one sitting -- drop in however many you have and
# run this cell; it figures out which protein each file belongs to on its own
# (matches rows by the UniProt accession column inside the TSV, not the filename).
#
# Merges into the same files Step 2 writes: intermediate/42_bindingdb_evidence_raw.csv
# and intermediate/42b_bindingdb_status.csv (marks covered genes OK). Safe to re-run.
# Step 2 itself will leave these genes alone on its next run since they're now OK.
#
# Run this AFTER Step 1. Run instead of (or alongside) Step 2 for whichever proteins
# you grab manually, then run Step 3 as usual.
# ============================================================
# Colab magic removed; dependency is declared in environment.yml
# !pip -q install pandas

import re
from pathlib import Path

import pandas as pd

from google.colab import drive
drive.mount('/content/drive', force_remount=False)

BASE_DIR = Path("/content/drive/MyDrive/KDM1A_compartment/strict_primary_sphere")
INTERMEDIATE_DIR = BASE_DIR / "intermediate"
MANUAL_DIR = INTERMEDIATE_DIR / "manual_bindingdb"
MANUAL_DIR.mkdir(parents=True, exist_ok=True)

EVIDENCE_PATH = INTERMEDIATE_DIR / "42_bindingdb_evidence_raw.csv"
STATUS_PATH = INTERMEDIATE_DIR / "42b_bindingdb_status.csv"

target_mapping_df = pd.read_csv(INTERMEDIATE_DIR / "40_target_mapping.csv")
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

tsv_files = sorted(MANUAL_DIR.glob("*.tsv"))
print(f"Found {len(tsv_files)} manually downloaded TSV file(s) in {MANUAL_DIR}")

# Real BindingDB TSV export column names (confirmed against a live downloaded file)
_ACTIVITY_COLUMNS = {"Ki (nM)": "Ki", "IC50 (nM)": "IC50", "Kd (nM)": "Kd", "EC50 (nM)": "EC50"}
_ACCESSION_COLUMN = "UniProt (SwissProt) Primary ID of Target Chain"
_RELATION_PATTERN = re.compile(r"^\s*(<=|>=|<|>|=)?\s*([\-+]?[0-9]*\.?[0-9]+)\s*$")


def parse_relation_value(raw):
    """Parses a raw activity string like '150', '>10000', '<=0.5' into (relation, float).
    Defaults relation to '=' when no comparison symbol is present. Returns (None, None)
    for blank/unparseable cells (BindingDB TSVs leave the other 3 activity columns blank
    for each row, so most cells here are legitimately empty)."""
    if raw is None or (isinstance(raw, float) and pd.isna(raw)):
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
unmatched_accessions = set()

for tsv_path in tsv_files:
    try:
        df = pd.read_csv(tsv_path, sep="\t", dtype=str, low_memory=False)
    except Exception as e:
        print(f"  [SKIPPED] {tsv_path.name}: could not read file ({e})")
        continue

    if _ACCESSION_COLUMN not in df.columns:
        print(f"  [SKIPPED] {tsv_path.name}: doesn't look like a BindingDB TSV export "
              f"(missing '{_ACCESSION_COLUMN}' column)")
        continue

    n_rows_used = 0
    for _, row in df.iterrows():
        acc = row.get(_ACCESSION_COLUMN)
        if pd.isna(acc) or acc not in accession_to_gene:
            if pd.notna(acc):
                unmatched_accessions.add(acc)
            continue
        gene, category = accession_to_gene[acc]
        for col_name, activity_type in _ACTIVITY_COLUMNS.items():
            relation, value = parse_relation_value(row.get(col_name))
            if value is None:
                continue
            new_evidence_rows.append({
                "Protein_Gene": gene, "Category": category, "UniProt_accession": acc,
                "Source_Database": "BindingDB", "Source_Compound_ID": row.get("BindingDB MonomerID"),
                "Source_Target_ID": acc, "Raw_SMILES": row.get("Ligand SMILES"),
                "Activity_Type": activity_type, "Original_Value": value, "Original_Unit": "nM",
                "Standard_Value_nM": value, "Relation": relation,
                "Assay_ID": None, "Assay_Description": None,
                "Publication_ID": row.get("PMID"), "pChEMBL_conversion_used": False,
            })
            genes_covered[gene] = genes_covered.get(gene, 0) + 1
            n_rows_used += 1
    print(f"  {tsv_path.name} -> {n_rows_used} activity record(s) matched to a known protein")

if unmatched_accessions:
    print(f"\n[NOTE] {len(unmatched_accessions)} UniProt accession(s) in your TSV(s) aren't among your 35 "
          f"target proteins, so their rows were skipped: {sorted(unmatched_accessions)}")

if not genes_covered:
    print("\nNo usable rows found -- check that you downloaded the right TSV files and dropped them in "
          f"{MANUAL_DIR}, then re-run this cell.")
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
        print(f"\n{n_failed} protein(s) still not covered: {still_failed}. Grab their TSVs manually too, "
              "or just run Step 3 now -- it'll proceed with ChEMBL-only data for whatever's still missing.")
    else:
        print("\nAll 35 proteins now have BindingDB coverage (via API and/or manual import). Next: run Step 3.")

#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- GAP-FILL STEP 2 of 2: reclassify + merge into a NEW v2 file
#
# One-time setup in Terminal:
#     pip3 install pandas numpy rdkit openpyxl python-calamine
#
# Run from the SAME folder as Step 1, which must also already contain
# the original KDM1A_ligand_binding_matrix.xlsx:
#     python3 kdm1a_gapfill_step2_merge_into_v2_local.py
#
# METHODOLOGY CHANGE FROM THE ORIGINAL FILE -- READ THIS
# --------------------------------------------------------
# The original matrix classified each (ligand, protein) pair with a
# narrow text/relation-based rule: POSITIVE = any numeric potency
# value at all (regardless of how weak), NEGATIVE = only an explicit
# ChEMBL curator comment like "not active"/"inactive" (BindingDB could
# never produce a 0 under that rule -- it has no such text field).
#
# This version switches to a standard NUMERIC POTENCY CUTOFF instead,
# applied uniformly to every Ki/Kd/IC50/EC50/ED50 record from BOTH
# ChEMBL and BindingDB (all converted to nM first):
#
#   BINDER      (1)  : at least one record with relation "=", "<", or
#                       "<=" and potency <= 1,000 nM
#   NON-BINDER  (0)  : at least one record with relation "=", ">", or
#                       ">=" and potency >= 10,000 nM
#   CONFLICT   (N/A) : both binder-supporting AND non-binder-supporting
#                       evidence exist for the same pair -- flagged on
#                       the Conflicts sheet, not silently picked one way
#   N/A              : no potency evidence in that range at all (grey
#                       zone between 1,000-10,000 nM, or no usable
#                       Ki/Kd/IC50/EC50/ED50 record for that pair --
#                       e.g. only "% Inhibition"/"FC"/rate-constant
#                       records, which have no nM value to threshold)
#
# WHY THIS MATTERS FOR BALANCE: under the numeric cutoff, BindingDB's
# own numeric affinities can finally produce a 0 (a clean/exceeded
# "Ki >= 10000 nM" is just as valid a non-binder call as ChEMBL's is).
# Checked directly against your real data before writing this: BindingDB
# alone contributes 9,253 non-binder-supporting records that were
# structurally impossible to count under the original rule. ChEMBL
# contributes another 8,080. Applying this cutoff to the EXISTING
# 32,582-ligand dataset alone (before adding any new data) changes the
# pair-level counts from roughly 24,144 binders / 8,744 non-binders to
# ~23,162 binders / ~9,889 non-binders / 549 flagged conflicts / rest
# grey-zone-or-no-potency-data. This script applies that cutoff
# consistently to BOTH the original data and the new KDM1A + gap-fill
# data in one pass, so the whole matrix uses one methodology, not a
# mix of two.
#
# Everything else about this step is unchanged from the original plan:
# it also adds KDM1A as a new column and fills in the 119 proteins
# that never got a BindingDB query. The original file is never opened
# for writing -- this always produces a separate KDM1A_ligand_binding_
# matrix_v2.xlsx.
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from python_calamine import CalamineWorkbook

BASE_DIR = Path.cwd()
GAPFILL_DIR = BASE_DIR / "gapfill_intermediate"
ORIGINAL_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix.xlsx"
OUTPUT_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix_v2.xlsx"

BINDER_CUTOFF_NM = 1000.0
NONBINDER_CUTOFF_NM = 10000.0
POTENCY_TYPES = ("Ki", "Kd", "IC50", "EC50", "ED50")
_UNIT_TO_NM = {"nm": 1.0, "um": 1_000.0, "micromolar": 1_000.0, "mm": 1_000_000.0,
               "pm": 0.001, "m": 1_000_000_000.0}


def canonical_smiles(raw):
    """Identical to the original notebook's cell-28 function -- no salt-stripping/
    uncharging, so it reproduces the exact same keys as the existing file."""
    if not raw or (isinstance(raw, float) and pd.isna(raw)):
        return None
    core = str(raw).split()[0].split("|")[0].strip()
    if not core:
        return None
    try:
        mol = Chem.MolFromSmiles(core)
        if mol is None:
            return None
        return Chem.MolToSmiles(mol, canonical=True)
    except Exception:
        return None


def ligand_identity_key(canonical_smi, chembl_id, bindingdb_id):
    if canonical_smi:
        return f"SMILES:{canonical_smi}"
    if pd.notna(chembl_id) and chembl_id:
        return f"CHEMBL:{chembl_id}"
    if pd.notna(bindingdb_id) and bindingdb_id:
        return f"BINDINGDB:{bindingdb_id}"
    return None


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


def main():
    if not ORIGINAL_XLSX.exists():
        raise SystemExit(f"Can't find {ORIGINAL_XLSX} -- run this from your KDM1A_compartment_analysis folder.")

    bdb_path = GAPFILL_DIR / "gapfill_bindingdb_evidence.csv"
    kdm1a_chembl_path = GAPFILL_DIR / "kdm1a_chembl_evidence.csv"
    if not bdb_path.exists() or not kdm1a_chembl_path.exists():
        raise SystemExit("Missing gapfill_intermediate/ files -- run kdm1a_gapfill_step1_fetch_local.py first.")

    status_path = GAPFILL_DIR / "gapfill_bindingdb_status.csv"
    if status_path.exists():
        status_df = pd.read_csv(status_path)
        n_failed = (status_df["status"] == "FAILED").sum()
        if n_failed:
            print(f"[WARNING] {n_failed} gene(s) still FAILED in Step 1 -- re-run Step 1 first for complete "
                  f"coverage. Continuing with what's available.")

    print("=" * 70)
    print("Loading original workbook...")
    print("=" * 70)
    wb = CalamineWorkbook.from_path(str(ORIGINAL_XLSX))

    ev_data = wb.get_sheet_by_name("Evidence_detail").to_python()
    ev_header, ev_rows = ev_data[0], ev_data[1:]
    old_evidence = pd.DataFrame(ev_rows, columns=ev_header)
    print(f"Loaded Evidence_detail: {len(old_evidence)} rows.")

    res_data = wb.get_sheet_by_name("ChEMBL_target_resolution").to_python()
    res_header, res_rows = res_data[0], res_data[1:]
    resolution_df = pd.DataFrame(res_rows, columns=res_header)
    orig_protein_genes = resolution_df["Protein_gene"].tolist()

    safety_data = wb.get_sheet_by_name("Safety_ceiling_hits").to_python()
    safety_header, safety_rows = safety_data[0], safety_data[1:]

    readme_rows = wb.get_sheet_by_name("README").to_python()

    # ---- Load + prep new evidence (KDM1A ChEMBL + gap-fill BindingDB) ----
    bdb_df = pd.read_csv(bdb_path)
    kdm1a_df = pd.read_csv(kdm1a_chembl_path)
    new_evidence = pd.concat([bdb_df, kdm1a_df], ignore_index=True) if len(kdm1a_df) else bdb_df
    print(f"\nNew evidence: {len(bdb_df)} BindingDB record(s) (KDM1A + 119 gap targets) "
          f"+ {len(kdm1a_df)} KDM1A ChEMBL record(s) = {len(new_evidence)} total.")

    new_evidence["Canonical_SMILES"] = new_evidence["Raw_SMILES"].apply(canonical_smiles)
    new_evidence["Ligand_key"] = new_evidence.apply(
        lambda r: ligand_identity_key(r["Canonical_SMILES"], r.get("Ligand_ChEMBL_ID"), r.get("Ligand_BindingDB_ID")),
        axis=1,
    )
    n_before = len(new_evidence)
    new_evidence = new_evidence[new_evidence["Ligand_key"].notna()].copy()
    if n_before > len(new_evidence):
        print(f"Dropped {n_before - len(new_evidence)} new record(s) with neither a parseable SMILES nor a source ID.")

    # ---- Combine old (already has Canonical_SMILES/Ligand_key from the original pipeline) + new ----
    keep_cols = ["Protein_gene", "UniProt_ID", "Source", "Ligand_ChEMBL_ID", "Ligand_BindingDB_ID",
                 "Raw_SMILES", "Standard_type", "Standard_relation", "Standard_value", "Standard_units",
                 "Activity_comment", "Data_validity_comment", "Assay_chembl_id", "Document_chembl_id",
                 "Canonical_SMILES", "Ligand_key"]
    combined = pd.concat([old_evidence[keep_cols], new_evidence[keep_cols]], ignore_index=True)
    n_before = len(combined)
    combined = combined[combined["Ligand_key"].notna()].copy()
    print(f"\nCombined evidence (old + new): {len(combined)} record(s) "
          f"({n_before - len(combined)} dropped -- no identifiable ligand).")

    # ---- Reclassify EVERYTHING with the numeric potency cutoff ----
    print(f"\nApplying numeric cutoff: binder <= {BINDER_CUTOFF_NM:.0f} nM, non-binder >= {NONBINDER_CUTOFF_NM:.0f} nM "
          f"(Ki/Kd/IC50/EC50/ED50 only -- rate constants, % Inhibition, FC etc. have no nM value and stay N/A)...")
    combined["Standard_Value_nM"] = combined.apply(
        lambda r: to_nM(r["Standard_type"], r["Standard_value"], r["Standard_units"]), axis=1
    )
    n_usable = combined["Standard_Value_nM"].notna().sum()
    print(f"  {n_usable}/{len(combined)} record(s) have a usable standardized nM value.")

    combined["relation"] = combined["Standard_relation"].fillna("=").replace("", "=")
    combined["sup_binder"] = (combined["Standard_Value_nM"].notna()
                               & combined["relation"].isin(["=", "<", "<="])
                               & (combined["Standard_Value_nM"] <= BINDER_CUTOFF_NM))
    combined["sup_nonbinder"] = (combined["Standard_Value_nM"].notna()
                                  & combined["relation"].isin(["=", ">", ">="])
                                  & (combined["Standard_Value_nM"] >= NONBINDER_CUTOFF_NM))

    pair_flags = combined.groupby(["Ligand_key", "Protein_gene"])[["sup_binder", "sup_nonbinder"]].any().reset_index()
    pair_flags["Vote"] = pd.Series(["N/A"] * len(pair_flags), dtype="object", index=pair_flags.index)
    pair_flags.loc[pair_flags["sup_binder"] & ~pair_flags["sup_nonbinder"], "Vote"] = 1
    pair_flags.loc[~pair_flags["sup_binder"] & pair_flags["sup_nonbinder"], "Vote"] = 0
    pair_flags.loc[pair_flags["sup_binder"] & pair_flags["sup_nonbinder"], "Vote"] = "conflict"
    vc = pair_flags["Vote"].value_counts(dropna=False)
    print(f"\nPair-level classification across the WHOLE matrix (old + new data):")
    print(vc.to_string())

    conflicts_df = pair_flags[pair_flags["Vote"] == "conflict"][["Ligand_key", "Protein_gene"]].copy()
    if len(conflicts_df):
        conflicts_df = conflicts_df.merge(
            combined.groupby(["Ligand_key", "Protein_gene"]).agg(
                N_records=("Standard_Value_nM", "size"),
                Median_binder_supporting_nM=("Standard_Value_nM", lambda s: s[(s <= BINDER_CUTOFF_NM)].median()),
                Median_nonbinder_supporting_nM=("Standard_Value_nM", lambda s: s[(s >= NONBINDER_CUTOFF_NM)].median()),
            ).reset_index(),
            on=["Ligand_key", "Protein_gene"], how="left",
        )
    print(f"{len(conflicts_df)} (ligand, protein) pair(s) had BOTH binder- and non-binder-supporting evidence "
          f"-- see the Conflicts sheet, these are N/A in the matrix, not silently picked one way.")

    # ---- Build unique-ligand identity map from the full combined evidence ----
    def _clean_join(s):
        vals = sorted(set(str(x).strip() for x in s if pd.notna(x) and str(x).strip() not in ("", "None", "nan")))
        return "; ".join(vals)

    ligand_id_map = combined.groupby("Ligand_key").agg(
        Canonical_SMILES=("Canonical_SMILES", lambda s: next((x for x in s if x), None)),
        ChEMBL_IDs=("Ligand_ChEMBL_ID", _clean_join),
        BindingDB_IDs=("Ligand_BindingDB_ID", _clean_join),
    ).reset_index().rename(columns={"Ligand_key": "Ligand_identity_key"})
    print(f"\n{len(ligand_id_map)} unique ligand(s) total (was 32,582 in the original file).")

    # ---- Pivot pair votes into the wide matrix ----
    pair_flags["Vote_out"] = pair_flags["Vote"].where(pair_flags["Vote"] != "conflict", "N/A")
    wide = pair_flags.pivot(index="Ligand_key", columns="Protein_gene", values="Vote_out")

    all_protein_genes = sorted(set(orig_protein_genes) | {"KDM1A"})
    wide = wide.reindex(columns=all_protein_genes)
    wide = wide.where(wide.notna(), "N/A")

    ligand_matrix = ligand_id_map.set_index("Ligand_identity_key").join(wide).reset_index()
    print(f"Final Ligand_matrix: {len(ligand_matrix)} ligand rows x {len(all_protein_genes)} protein columns "
          f"(was 32,582 x {len(orig_protein_genes)}).")

    n_ones_kdm1a = int((ligand_matrix["KDM1A"] == 1).sum())
    n_zeros_kdm1a = int((ligand_matrix["KDM1A"] == 0).sum())
    print(f"KDM1A column: {n_ones_kdm1a} binder(s), {n_zeros_kdm1a} non-binder(s), rest N/A.")

    # ---- Update ChEMBL_target_resolution: add KDM1A's row ----
    kdm1a_res_path = GAPFILL_DIR / "kdm1a_chembl_target_resolution.txt"
    kdm1a_target_id, kdm1a_target_name = "Not available", "No ChEMBL SINGLE PROTEIN human target found"
    if kdm1a_res_path.exists():
        line = kdm1a_res_path.read_text().strip()
        if "\t" in line:
            kdm1a_target_id, kdm1a_target_name = line.split("\t", 1)
    resolution_df = pd.concat([resolution_df, pd.DataFrame([{
        "Protein_gene": "KDM1A", "UniProt_ID": "O60341",
        "ChEMBL_target_chembl_id": kdm1a_target_id, "ChEMBL_target_name": kdm1a_target_name,
    }])], ignore_index=True)

    # ---- Evidence_detail: combined old + new, with the new Standard_Value_nM column ----
    evidence_out = combined[["Protein_gene", "UniProt_ID", "Source", "Ligand_ChEMBL_ID", "Ligand_BindingDB_ID",
                              "Raw_SMILES", "Standard_type", "Standard_relation", "Standard_value", "Standard_units",
                              "Activity_comment", "Data_validity_comment", "Assay_chembl_id", "Document_chembl_id",
                              "Standard_Value_nM", "Canonical_SMILES", "Ligand_key"]].copy()
    print(f"Evidence_detail: {len(evidence_out)} rows (was {len(old_evidence)}).")

    # ---- README ----
    import datetime
    original_readme_text = "\n".join("".join(str(c) for c in r if c is not None) for r in readme_rows)
    gapfill_note = f"""

V2 UPDATE ({datetime.datetime.utcnow().isoformat()}Z) -- READ THIS, METHODOLOGY CHANGED
Two things changed from the original file, via kdm1a_gapfill_step1/2_local.py:

1. RECLASSIFIED EVERYTHING with a numeric potency cutoff instead of the original
   text/relation-based rule:
     BINDER (1)     : Ki/Kd/IC50/EC50/ED50 <= {BINDER_CUTOFF_NM:.0f} nM (relation =, <, or <=)
     NON-BINDER (0) : Ki/Kd/IC50/EC50/ED50 >= {NONBINDER_CUTOFF_NM:.0f} nM (relation =, >, or >=)
     CONFLICT       : both binder- and non-binder-supporting evidence exist for the
                       same pair -- N/A in the matrix, listed on the Conflicts sheet
     N/A            : grey-zone potency, or no usable Ki/Kd/IC50/EC50/ED50 record at
                       all for that pair (rate constants, % Inhibition, FC, etc. have
                       no nM value to threshold and are excluded from classification,
                       though still present as raw rows in Evidence_detail)
   This matters most for BindingDB: under the original rule BindingDB could NEVER
   produce a 0 (no explicit "does not bind" field). Under the numeric cutoff its own
   affinity values count on equal footing with ChEMBL's, which is what actually grows
   the non-binder count.
2. KDM1A added as a new scored column ({n_ones_kdm1a} binders, {n_zeros_kdm1a} non-binders,
   rest N/A) -- it was previously excluded, only ever the bait protein.
   BindingDB also queried directly by UniProt accession for 119 protein(s) that never
   got a BindingDB query in the original run (107 of these had no resolvable ChEMBL
   SINGLE PROTEIN target at all, so the original pipeline had nothing to loop over for
   them -- BindingDB doesn't need a ChEMBL target ID, so this was a fixable gap).

Because this is a full reclassification (not just new cells added), counts for
EXISTING proteins changed too, not just the new/gap-filled ones -- see the Summary
printed by the script for exact before/after numbers. Original file
(KDM1A_ligand_binding_matrix.xlsx) was left completely untouched; this is a separate
v2 file.
"""
    full_readme_text = original_readme_text + gapfill_note

    # ---- Write v2 workbook ----
    print(f"\nWriting {OUTPUT_XLSX}...")
    with pd.ExcelWriter(OUTPUT_XLSX, engine="openpyxl") as writer:
        pd.DataFrame({"README": full_readme_text.split("\n")}).to_excel(writer, sheet_name="README", index=False, header=False)
        ligand_matrix.to_excel(writer, sheet_name="Ligand_matrix", index=False)
        evidence_out.to_excel(writer, sheet_name="Evidence_detail", index=False)
        resolution_df.to_excel(writer, sheet_name="ChEMBL_target_resolution", index=False)
        conflicts_df.to_excel(writer, sheet_name="Conflicts", index=False)
        pd.DataFrame(safety_rows, columns=safety_header).to_excel(writer, sheet_name="Safety_ceiling_hits", index=False)

    print(f"\nDONE. Wrote {OUTPUT_XLSX.name} -- original file untouched.")
    print(f"Summary: {len(ligand_matrix)} ligands x {len(all_protein_genes)} proteins.")
    print(f"Whole-matrix totals -- binders: {(vc.get(1,0))}, non-binders: {(vc.get(0,0))}, "
          f"conflicts: {(vc.get('conflict',0))}, N/A: {(vc.get('N/A',0))}.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# ============================================================
# LIGAND MATRIX -- STEP 3 of 3: merge, standardize, classify, export (TERMINAL VERSION)
#
# One-time setup in Terminal:
#     pip3 install rdkit pandas numpy openpyxl
#
# Run from the SAME folder you ran Steps 1 and 2 in:
#     python3 ligand_matrix_step3_merge_classify_export_local.py
#
# Reads the ChEMBL evidence (Step 1) and BindingDB evidence (Step 2)
# from the local intermediate/ folder, standardizes every ligand
# structure with RDKit (salt stripping + neutralization + canonical
# SMILES + InChIKey), merges the same ligand across both databases via
# InChIKey, classifies every ligand-protein pair (Binder/Non-binder/
# grey-zone/conflict), and exports the final 6-sheet Excel workbook +
# 6 companion CSVs -- all into the current folder.
#
# CLASSIFICATION RULES (applied per unique ligand-protein pair):
#   Binder      : exact/censored evidence <= 1000 nM, label 1
#   Non-binder  : exact/censored evidence >= 10000 nM, label 0
#   Grey-zone   : all usable evidence strictly between 1000-10000 nM, NA
#   Conflict    : both binder-supporting AND non-binder-supporting
#                 evidence exist for the same pair -> NA, flagged
#   Untested    : no evidence at all -> NA (never 0)
#   Potency matrix cell = median of EXACT ("=") numeric nM values only.
#
# Run this AFTER Steps 1 and 2 (Step 2 should show 0 FAILED before you
# run this, otherwise you'll just be missing some BindingDB coverage).
# Safe to re-run any time.
# ============================================================

from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import SaltRemover, inchi
from rdkit.Chem.MolStandardize import rdMolStandardize

BASE_DIR = Path.cwd()
INTERMEDIATE_DIR = BASE_DIR / "intermediate"

BINDER_CUTOFF_NM = 1000.0
NONBINDER_CUTOFF_NM = 10000.0
OUTPUT_XLSX = BASE_DIR / "Cell_Death_Protein_Ligand_Matrix.xlsx"

_salt_remover = SaltRemover.SaltRemover()
_uncharger = rdMolStandardize.Uncharger()


def standardize_ligand(smiles):
    if not smiles or pd.isna(smiles):
        return None
    try:
        mol = Chem.MolFromSmiles(str(smiles))
        if mol is None:
            return None
        mol = rdMolStandardize.FragmentParent(mol)  # strips salts/counterions, keeps largest organic fragment
        mol = _salt_remover.StripMol(mol, dontRemoveEverything=True)
        # FragmentParent alone can leave a salt's parent structure charged (e.g. a sodium
        # carboxylate salt's acid fragment comes out as the carboxylate anion, not the neutral
        # acid). Without neutralizing, the SAME ligand pulled as a salt from ChEMBL and as a free
        # acid/base from BindingDB would get different InChIKeys and silently fail to merge.
        mol = _uncharger.uncharge(mol)
        canonical_smiles = Chem.MolToSmiles(mol, canonical=True)
        std_inchikey = inchi.MolToInchiKey(mol)
        if not std_inchikey:
            return None
        return canonical_smiles, std_inchikey
    except Exception:
        return None


def main():
    target_mapping_df = pd.read_csv(INTERMEDIATE_DIR / "40_target_mapping.csv")
    chembl_df = pd.read_csv(INTERMEDIATE_DIR / "41_chembl_evidence_raw.csv")
    bindingdb_path = INTERMEDIATE_DIR / "42_bindingdb_evidence_raw.csv"
    bindingdb_df = pd.read_csv(bindingdb_path) if bindingdb_path.exists() else pd.DataFrame()

    status_path = INTERMEDIATE_DIR / "42b_bindingdb_status.csv"
    if status_path.exists():
        status_df = pd.read_csv(status_path)
        n_failed = (status_df["status"] == "FAILED").sum()
        if n_failed:
            print(f"[WARNING] {n_failed} protein(s) still have FAILED BindingDB status -- re-run Step 2 first "
                  f"if you want complete BindingDB coverage. Continuing with what's available.")

    evidence_df = pd.concat([chembl_df, bindingdb_df], ignore_index=True) if len(bindingdb_df) else chembl_df.copy()
    all_genes = target_mapping_df["requested_gene"].tolist()

    print(f"Loaded {len(chembl_df)} ChEMBL + {len(bindingdb_df)} BindingDB raw evidence records "
          f"({len(evidence_df)} total) for {len(all_genes)} proteins.")

    if len(evidence_df) == 0:
        raise RuntimeError("No activity records found in intermediate/41_chembl_evidence_raw.csv or "
                            "42_bindingdb_evidence_raw.csv -- run Steps 1 and 2 first.")

    # ---- De-dup exact duplicate raw activity records ----
    n_before_dedup = len(evidence_df)
    evidence_df = evidence_df.drop_duplicates(
        subset=["Source_Database", "Source_Compound_ID", "Source_Target_ID", "Activity_Type", "Standard_Value_nM", "Assay_ID"]
    )
    print(f"Removed {n_before_dedup - len(evidence_df)} exact duplicate activity record(s).")

    # ---- RDKit standardization ----
    print("\nStandardizing ligand structures with RDKit...")
    unique_smiles = evidence_df["Raw_SMILES"].dropna().unique()
    smiles_to_std = {}
    n_std_failed = 0
    for smi in unique_smiles:
        result = standardize_ligand(smi)
        if result is None:
            n_std_failed += 1
            continue
        smiles_to_std[smi] = result
    print(f"Standardized {len(smiles_to_std)}/{len(unique_smiles)} SMILES successfully "
          f"({n_std_failed} failed to parse/standardize and were dropped).")

    evidence_df["Canonical_SMILES"] = evidence_df["Raw_SMILES"].map(lambda s: smiles_to_std.get(s, (None, None))[0])
    evidence_df["Standard_InChIKey"] = evidence_df["Raw_SMILES"].map(lambda s: smiles_to_std.get(s, (None, None))[1])

    n_no_structure = evidence_df["Standard_InChIKey"].isna().sum()
    if n_no_structure:
        print(f"[NOTE] {n_no_structure} evidence record(s) have no usable standardized structure -- "
              f"retained in the long-format evidence sheet, excluded from the InChIKey-based matrices.")

    # ---- Assign one Ligand_ID per unique InChIKey (merges ligand across ChEMBL + BindingDB) ----
    structured = evidence_df[evidence_df["Standard_InChIKey"].notna()].copy()
    unique_ligands = structured.drop_duplicates(subset=["Standard_InChIKey"])[["Standard_InChIKey", "Canonical_SMILES"]].reset_index(drop=True)
    unique_ligands["Ligand_ID"] = ["LIG_" + str(i + 1).zfill(5) for i in range(len(unique_ligands))]
    inchikey_to_ligandid = dict(zip(unique_ligands["Standard_InChIKey"], unique_ligands["Ligand_ID"]))
    structured["Ligand_ID"] = structured["Standard_InChIKey"].map(inchikey_to_ligandid)

    chembl_ids_by_ligand = (structured[structured["Source_Database"] == "ChEMBL"]
                             .groupby("Ligand_ID")["Source_Compound_ID"].apply(lambda s: "; ".join(sorted(set(s.dropna())))))
    bindingdb_ids_by_ligand = (structured[structured["Source_Database"] == "BindingDB"]
                                .groupby("Ligand_ID")["Source_Compound_ID"].apply(lambda s: "; ".join(sorted(set(s.astype(str).dropna())))))
    unique_ligands["ChEMBL_IDs"] = unique_ligands["Ligand_ID"].map(chembl_ids_by_ligand).fillna("")
    unique_ligands["BindingDB_IDs"] = unique_ligands["Ligand_ID"].map(bindingdb_ids_by_ligand).fillna("")
    unique_ligands["Preferred_Name"] = unique_ligands["ChEMBL_IDs"].where(unique_ligands["ChEMBL_IDs"] != "", unique_ligands["BindingDB_IDs"])

    print(f"\n{len(unique_ligands)} unique ligands after InChIKey-based merge across ChEMBL + BindingDB.")

    # ---- Classify every (Ligand, Protein) pair ----
    print("\nClassifying every ligand-protein pair (Binder / Non-binder / grey-zone / conflict)...")

    conflict_rows = []
    pairs = structured.groupby(["Ligand_ID", "Protein_Gene"])

    n_binder = n_nonbinder = n_greyzone = n_conflict = 0
    pair_classifications = {}

    for (ligand_id, gene), grp in pairs:
        supports_binder = ((grp["Relation"].isin(["=", "<", "<="])) & (grp["Standard_Value_nM"] <= BINDER_CUTOFF_NM)).any()
        supports_nonbinder = ((grp["Relation"].isin(["=", ">", ">="])) & (grp["Standard_Value_nM"] >= NONBINDER_CUTOFF_NM)).any()
        exact_vals = grp.loc[grp["Relation"] == "=", "Standard_Value_nM"]
        median_nm = float(exact_vals.median()) if len(exact_vals) else None

        if supports_binder and supports_nonbinder:
            label = None
            n_conflict += 1
            conflict_rows.append({
                "Ligand_ID": ligand_id, "Protein_Gene": gene, "Median_exact_nM": median_nm,
                "Reason": "Both binder-supporting (<=1000nM) and non-binder-supporting (>=10000nM) "
                          "evidence exist for this pair.",
                "N_records": len(grp), "N_ChEMBL_records": (grp["Source_Database"] == "ChEMBL").sum(),
                "N_BindingDB_records": (grp["Source_Database"] == "BindingDB").sum(),
            })
        elif supports_binder:
            label = 1
            n_binder += 1
        elif supports_nonbinder:
            label = 0
            n_nonbinder += 1
        else:
            label = None
            n_greyzone += 1

        pair_classifications[(ligand_id, gene)] = (label, median_nm)

    print(f"Classified {len(pair_classifications)} unique ligand-protein pairs:")
    print(f"  Binder (1):      {n_binder}")
    print(f"  Non-binder (0):  {n_nonbinder}")
    print(f"  Grey-zone (NA):  {n_greyzone}")
    print(f"  Conflict (NA):   {n_conflict}")

    # ---- Build Binary_Matrix and Potency_nM_Matrix ----
    binary_matrix = unique_ligands[["Ligand_ID", "Preferred_Name", "Canonical_SMILES", "Standard_InChIKey",
                                     "ChEMBL_IDs", "BindingDB_IDs"]].copy()
    potency_matrix = binary_matrix.copy()

    for gene in all_genes:
        binary_col, potency_col = [], []
        for lig_id in binary_matrix["Ligand_ID"]:
            label, median_nm = pair_classifications.get((lig_id, gene), (None, None))
            binary_col.append(label if label is not None else pd.NA)
            potency_col.append(median_nm if median_nm is not None else pd.NA)
        binary_matrix[gene] = binary_col
        potency_matrix[gene] = potency_col

    conflicts_df = pd.DataFrame(conflict_rows)

    # ---- Evidence_Long_Format ----
    evidence_long = structured.merge(
        unique_ligands[["Ligand_ID", "Preferred_Name"]], on="Ligand_ID", how="left"
    )[["Ligand_ID", "Preferred_Name", "Canonical_SMILES", "Standard_InChIKey", "Protein_Gene", "UniProt_accession",
       "Source_Database", "Source_Compound_ID", "Source_Target_ID", "Activity_Type", "Original_Value",
       "Original_Unit", "Standard_Value_nM", "Relation", "Assay_ID", "Assay_Description", "Publication_ID"]].copy()
    evidence_long["Target_Mapping_Status"] = evidence_long["Protein_Gene"].map(
        target_mapping_df.set_index("requested_gene")["mapping_status"]
    )

    unstructured = evidence_df[evidence_df["Standard_InChIKey"].isna()].copy()
    if len(unstructured):
        unstructured_long = unstructured.rename(columns={"Raw_SMILES": "Canonical_SMILES"})[
            ["Protein_Gene", "UniProt_accession", "Source_Database", "Source_Compound_ID", "Source_Target_ID",
             "Activity_Type", "Original_Value", "Original_Unit", "Standard_Value_nM", "Relation",
             "Assay_ID", "Assay_Description", "Publication_ID"]
        ].copy()
        unstructured_long["Ligand_ID"] = "UNSTRUCTURED"
        unstructured_long["Preferred_Name"] = unstructured_long["Source_Compound_ID"]
        unstructured_long["Standard_InChIKey"] = None
        unstructured_long["Target_Mapping_Status"] = unstructured_long["Protein_Gene"].map(
            target_mapping_df.set_index("requested_gene")["mapping_status"]
        )
        evidence_long = pd.concat([evidence_long, unstructured_long], ignore_index=True)

    # ---- Summary sheet ----
    n_chembl_by_gene = chembl_df.groupby("Protein_Gene").size() if len(chembl_df) else pd.Series(dtype=int)
    n_bindingdb_by_gene = bindingdb_df.groupby("Protein_Gene").size() if len(bindingdb_df) else pd.Series(dtype=int)

    summary_rows = []
    for _, map_row in target_mapping_df.iterrows():
        gene, cat = map_row["requested_gene"], map_row["Category"]
        gene_pairs = {k: v for k, v in pair_classifications.items() if k[1] == gene}
        labels = [v[0] for v in gene_pairs.values()]
        n_binders = sum(1 for l in labels if l == 1)
        n_nonbinders = sum(1 for l in labels if l == 0)
        n_grey_or_untested = sum(1 for l in labels if l is None)
        n_conf = sum(1 for c in conflict_rows if c["Protein_Gene"] == gene)
        summary_rows.append({
            "Protein_Gene": gene, "Category": cat, "UniProt_accession": map_row["UniProt_accession"],
            "Mapping_status": map_row["mapping_status"],
            "Total_unique_ligands_tested": len(gene_pairs),
            "N_binders": n_binders, "N_nonbinders": n_nonbinders,
            "N_greyzone_or_unclassified": n_grey_or_untested - n_conf, "N_conflicts": n_conf,
            "N_ChEMBL_records": int(n_chembl_by_gene.get(gene, 0)), "N_BindingDB_records": int(n_bindingdb_by_gene.get(gene, 0)),
        })
    summary_df = pd.DataFrame(summary_rows)

    # ---- QC printout ----
    print("\n" + "=" * 70)
    print("QUALITY CONTROL SUMMARY")
    print("=" * 70)
    print(f"Binary_Matrix shape:          {binary_matrix.shape}")
    print(f"Potency_nM_Matrix shape:      {potency_matrix.shape}")
    print(f"Evidence_Long_Format shape:   {evidence_long.shape}")
    print(f"Conflicts shape:              {conflicts_df.shape}")
    print(f"Target_Mapping shape:         {target_mapping_df.shape}")
    print(f"Summary shape:                {summary_df.shape}")

    _bad_nm = evidence_long["Standard_Value_nM"].dropna()
    if (_bad_nm <= 0).any():
        print(f"[WARNING] {(_bad_nm <= 0).sum()} record(s) have a non-positive standardized nM value.")
    else:
        print("All standardized nM values confirmed positive.")

    print(f"\nBinary matrix cell counts across all proteins: "
          f"1={int((binary_matrix[all_genes] == 1).sum().sum())}  "
          f"0={int((binary_matrix[all_genes] == 0).sum().sum())}  "
          f"NA={int(binary_matrix[all_genes].isna().sum().sum())}")
    print(f"Grey-zone pairs: {n_greyzone}   Conflict pairs: {n_conflict}")

    print("\nFirst 5 rows of Binary_Matrix:")
    print(binary_matrix.head(5).to_string(index=False))
    print("\nFirst 5 rows of Potency_nM_Matrix:")
    print(potency_matrix.head(5).to_string(index=False))
    print("\nSummary sheet:")
    pd.set_option("display.max_rows", None)
    pd.set_option("display.width", 200)
    print(summary_df.to_string(index=False))

    # ---- Export -- one Excel workbook (6 sheets) + 6 companion CSVs, all to the current folder ----
    print("\n" + "=" * 70)
    print(f"Writing {OUTPUT_XLSX} and companion CSVs...")
    print("=" * 70)

    with pd.ExcelWriter(OUTPUT_XLSX, engine="openpyxl") as writer:
        binary_matrix.to_excel(writer, sheet_name="Binary_Matrix", index=False)
        potency_matrix.to_excel(writer, sheet_name="Potency_nM_Matrix", index=False)
        evidence_long.to_excel(writer, sheet_name="Evidence_Long_Format", index=False)
        conflicts_df.to_excel(writer, sheet_name="Conflicts", index=False)
        target_mapping_df.to_excel(writer, sheet_name="Target_Mapping", index=False)
        summary_df.to_excel(writer, sheet_name="Summary", index=False)

    binary_matrix.to_csv(BASE_DIR / "Binary_Matrix.csv", index=False)
    potency_matrix.to_csv(BASE_DIR / "Potency_nM_Matrix.csv", index=False)
    evidence_long.to_csv(BASE_DIR / "Evidence_Long_Format.csv", index=False)
    conflicts_df.to_csv(BASE_DIR / "Conflicts.csv", index=False)
    target_mapping_df.to_csv(BASE_DIR / "Target_Mapping.csv", index=False)
    summary_df.to_csv(BASE_DIR / "Summary.csv", index=False)

    print(f"Saved {OUTPUT_XLSX.name} + 6 CSVs to {BASE_DIR}")
    print("\nDONE.")


if __name__ == "__main__":
    main()

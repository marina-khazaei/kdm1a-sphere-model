#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- STEP 8: per-protein scaffold diversity check
#
# One-time setup in Terminal:
#     pip3 install pandas rdkit python-calamine
#
# Run from your KDM1A_compartment_analysis folder (needs
# KDM1A_ligand_binding_matrix_v4.xlsx):
#     python3 kdm1a_step8_scaffold_diversity_local.py
#
# WHY THIS EXISTS
# ---------------
# A protein showing "5209 binders" doesn't tell you whether that's
# 5209 genuinely different chemical series, or 40 real series with
# ~130 close analogs each (a medicinal chemistry optimization campaign
# will do exactly that -- make hundreds of small variations on one
# core scaffold). If it's the latter, a model "trained on 5209
# examples" for that protein is really only seeing ~40 independent
# data points, and naive random splitting (or not checking this at
# all) would massively overstate how much real signal you have.
#
# This computes each protein's Bemis-Murcko scaffold diversity among
# its BINDER compounds: how many distinct scaffolds, and how
# concentrated the ligand set is in its single largest scaffold
# cluster (the strongest single overtraining red flag).
#
# OUTPUT: kdm1a_scaffold_diversity_by_protein.csv, one row per protein
# with >=1 binder compound, sorted by N_binders descending (so the
# proteins your model would lean on most are at the top).
# ============================================================

from pathlib import Path

import pandas as pd
from python_calamine import CalamineWorkbook
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

BASE_DIR = Path.cwd()
V4_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix_v4.xlsx"
OUTPUT_CSV = BASE_DIR / "kdm1a_scaffold_diversity_by_protein.csv"

META_COLS = ["Ligand_identity_key", "Canonical_SMILES", "ChEMBL_IDs", "BindingDB_IDs", "Sources"]


def get_scaffold(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    try:
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
        return scaffold if scaffold else f"ACYCLIC:{smi}"  # acyclic compounds have no ring scaffold
    except Exception:
        return None


def main():
    if not V4_XLSX.exists():
        raise SystemExit(f"Can't find {V4_XLSX} -- run this from your KDM1A_compartment_analysis folder.")

    print("=" * 70)
    print("Loading v4 Ligand_matrix...")
    print("=" * 70)
    wb = CalamineWorkbook.from_path(str(V4_XLSX))
    sheet = wb.get_sheet_by_name("Ligand_matrix").to_python()
    header, rows = sheet[0], sheet[1:]
    df = pd.DataFrame(rows, columns=header)
    protein_cols = [c for c in header if c not in META_COLS]

    def to_f(v):
        if v is None:
            return None
        s = str(v).strip()
        if s in ("", "N/A", "nan", "None", "conflict"):
            return None
        try:
            return float(s)
        except ValueError:
            return None

    print("Computing Bemis-Murcko scaffolds for every unique compound (cached once, reused per protein)...")
    unique_smiles = df["Canonical_SMILES"].dropna().unique()
    scaffold_cache = {smi: get_scaffold(smi) for smi in unique_smiles}
    print(f"  {len(unique_smiles)} unique compound(s), {len(set(v for v in scaffold_cache.values() if v))} "
          f"unique scaffold(s) overall.")

    results = []
    for i, protein in enumerate(protein_cols):
        col = df[protein].apply(to_f)
        binder_smiles = df.loc[col == 1.0, "Canonical_SMILES"].dropna().tolist()
        if not binder_smiles:
            continue
        scaffolds = [scaffold_cache.get(smi) for smi in binder_smiles]
        scaffolds = [s for s in scaffolds if s is not None]
        n_binders = len(binder_smiles)
        n_scaffolds = len(set(scaffolds))
        scaffold_counts = pd.Series(scaffolds).value_counts()
        max_cluster = int(scaffold_counts.iloc[0]) if len(scaffold_counts) else 0
        results.append({
            "Protein_gene": protein,
            "N_binders": n_binders,
            "N_distinct_scaffolds": n_scaffolds,
            "Scaffold_diversity_ratio": round(n_scaffolds / n_binders, 3) if n_binders else None,
            "Max_ligands_in_one_scaffold": max_cluster,
            "Pct_in_largest_scaffold": round(100 * max_cluster / n_binders, 1) if n_binders else None,
        })
        if (i + 1) % 50 == 0:
            print(f"  ...{i + 1}/{len(protein_cols)} protein(s) processed")

    result_df = pd.DataFrame(results).sort_values("N_binders", ascending=False).reset_index(drop=True)
    result_df.to_csv(OUTPUT_CSV, index=False)

    print(f"\nSaved {OUTPUT_CSV.name} ({len(result_df)} protein(s) with >=1 binder).")
    print("\nTop 15 by N_binders -- watch Scaffold_diversity_ratio (close to 0 = mostly analogs of one series;")
    print("close to 1 = genuinely diverse chemical matter):")
    print(result_df.head(15).to_string(index=False))
    print("\nProteins where >70% of binders sit in a SINGLE scaffold cluster (strongest overtraining flag):")
    flagged = result_df[result_df["Pct_in_largest_scaffold"] > 70]
    print(flagged.to_string(index=False) if len(flagged) else "  (none)")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- STEP 6: merge ChEMBL functional-assay evidence
# into v3, producing v4
#
# One-time setup in Terminal:
#     pip3 install pandas numpy rdkit openpyxl python-calamine
#
# Run from the SAME folder as Steps 1-5, which must already contain
# KDM1A_ligand_binding_matrix_v2.xlsx (for the base Evidence_detail)
# and gapfill_intermediate/step3_pdb_evidence.csv, step3_pubchem_evidence.csv,
# step5_chembl_functional_evidence.csv:
#     python3 kdm1a_step6_merge_chembl_functional_v4_local.py
#
# Rebuilds the whole-matrix classification from FIVE evidence streams
# now (v2's ChEMBL-binding/BindingDB, PDB, PubChem, and the new ChEMBL
# functional-assay records from Step 5), using the SAME numeric-cutoff
# rule as every prior step (<=1000nM binder, >=10000nM non-binder,
# both = conflict). This specifically targets the 67 proteins in v3
# that had 100% binder / 0% non-binder evidence -- functional assays
# are the first source in this whole pipeline that can add a genuine
# non-binder for 43 of those 67 (the ones with a resolvable ChEMBL
# target; the other 24 have no ChEMBL target and are unaffected).
#
# Writes KDM1A_ligand_binding_matrix_v4.xlsx. v3 is left untouched.
# ============================================================

import shutil
import tempfile
from pathlib import Path

import pandas as pd
from rdkit import Chem
from python_calamine import CalamineWorkbook

BASE_DIR = Path.cwd()
GAPFILL_DIR = BASE_DIR / "gapfill_intermediate"
V2_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix_v2.xlsx"
V3_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix_v3.xlsx"
OUTPUT_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix_v4.xlsx"

BINDER_CUTOFF_NM = 1000.0
NONBINDER_CUTOFF_NM = 10000.0


def canonical_smiles(raw):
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


def ligand_identity_key(canonical_smi, fallback_id):
    if canonical_smi:
        return f"SMILES:{canonical_smi}"
    if pd.notna(fallback_id) and fallback_id:
        return f"OTHER:{fallback_id}"
    return None


def _clean_join(s):
    vals = sorted(set(str(x).strip() for x in s if pd.notna(x) and str(x).strip() not in ("", "None", "nan")))
    return "; ".join(vals)


def main():
    if not V2_XLSX.exists():
        raise SystemExit(f"Can't find {V2_XLSX} -- run Step 2 first.")
    if not V3_XLSX.exists():
        raise SystemExit(f"Can't find {V3_XLSX} -- run Steps 3-4 first.")

    pdb_path = GAPFILL_DIR / "step3_pdb_evidence.csv"
    pubchem_path = GAPFILL_DIR / "step3_pubchem_evidence.csv"
    functional_path = GAPFILL_DIR / "step5_chembl_functional_evidence.csv"
    if not functional_path.exists():
        raise SystemExit("No Step 5 evidence file found -- run kdm1a_step5_chembl_functional_fetch_local.py first.")

    print("=" * 70)
    print("Loading v2 (base evidence) + v3 (protein list/metadata) workbooks...")
    print("=" * 70)
    wb2 = CalamineWorkbook.from_path(str(V2_XLSX))
    wb3 = CalamineWorkbook.from_path(str(V3_XLSX))

    ev_data = wb2.get_sheet_by_name("Evidence_detail").to_python()
    ev_header, ev_rows = ev_data[0], ev_data[1:]
    v2_evidence = pd.DataFrame(ev_rows, columns=ev_header)
    print(f"Loaded v2 Evidence_detail: {len(v2_evidence)} rows (ChEMBL binding + BindingDB, already classified).")

    res_data = wb3.get_sheet_by_name("ChEMBL_target_resolution").to_python()
    res_header, res_rows = res_data[0], res_data[1:]
    resolution_df = pd.DataFrame(res_rows, columns=res_header)
    all_protein_genes = resolution_df["Protein_gene"].tolist()

    safety_data = wb3.get_sheet_by_name("Safety_ceiling_hits").to_python()
    safety_header, safety_rows = safety_data[0], safety_data[1:]
    readme_rows = wb3.get_sheet_by_name("README").to_python()

    v2_evidence["sup_binder"] = (
        pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce").notna()
        & v2_evidence["Standard_relation"].fillna("=").replace("", "=").isin(["=", "<", "<="])
        & (pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce") <= BINDER_CUTOFF_NM)
    )
    v2_evidence["sup_nonbinder"] = (
        pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce").notna()
        & v2_evidence["Standard_relation"].fillna("=").replace("", "=").isin(["=", ">", ">="])
        & (pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce") >= NONBINDER_CUTOFF_NM)
    )
    v2_ev_slim = v2_evidence[["Ligand_key", "Protein_gene", "sup_binder", "sup_nonbinder",
                               "Canonical_SMILES", "Ligand_ChEMBL_ID", "Ligand_BindingDB_ID"]].copy()
    v2_ev_slim["Source"] = "ChEMBL/BindingDB"

    pdb_slim = pd.DataFrame()
    if pdb_path.exists() and pdb_path.stat().st_size > 0:
        pdb_df = pd.read_csv(pdb_path)
        print(f"Loaded {len(pdb_df)} PDB co-crystallized ligand record(s).")
        pdb_df["Canonical_SMILES"] = pdb_df["Raw_SMILES"].apply(canonical_smiles)
        pdb_df["Ligand_key"] = pdb_df.apply(
            lambda r: ligand_identity_key(r["Canonical_SMILES"], r.get("Ligand_PDB_ID")), axis=1)
        pdb_df = pdb_df[pdb_df["Ligand_key"].notna()].copy()
        pdb_df["sup_binder"] = True
        pdb_df["sup_nonbinder"] = False
        pdb_df["Source"] = "PDB"
        pdb_slim = pdb_df[["Ligand_key", "Protein_gene", "sup_binder", "sup_nonbinder",
                            "Canonical_SMILES", "Source"]].copy()

    pubchem_slim = pd.DataFrame()
    if pubchem_path.exists() and pubchem_path.stat().st_size > 0:
        pubchem_df = pd.read_csv(pubchem_path)
        print(f"Loaded {len(pubchem_df)} PubChem BioAssay outcome record(s).")
        pubchem_df["Canonical_SMILES"] = pubchem_df["Raw_SMILES"].apply(canonical_smiles)
        pubchem_df["Ligand_key"] = pubchem_df.apply(
            lambda r: ligand_identity_key(r["Canonical_SMILES"], r.get("Ligand_PubChem_CID")), axis=1)
        pubchem_df = pubchem_df[pubchem_df["Ligand_key"].notna()].copy()
        pubchem_df["sup_binder"] = pubchem_df["Outcome"] == "active"
        pubchem_df["sup_nonbinder"] = pubchem_df["Outcome"] == "inactive"
        pubchem_df["Source"] = "PubChem"
        pubchem_slim = pubchem_df[["Ligand_key", "Protein_gene", "sup_binder", "sup_nonbinder",
                                    "Canonical_SMILES", "Source"]].copy()

    func_slim = pd.DataFrame()
    if functional_path.exists() and functional_path.stat().st_size > 0:
        func_df = pd.read_csv(functional_path)
        print(f"Loaded {len(func_df)} ChEMBL functional-assay record(s).")
        func_df["Canonical_SMILES"] = func_df["Raw_SMILES"].apply(canonical_smiles)
        func_df["Ligand_key"] = func_df.apply(
            lambda r: ligand_identity_key(r["Canonical_SMILES"], r.get("Ligand_ChEMBL_ID")), axis=1)
        func_df = func_df[func_df["Ligand_key"].notna()].copy()
        func_df["sup_binder"] = (
            pd.to_numeric(func_df["Standard_Value_nM"], errors="coerce").notna()
            & func_df["Standard_relation"].fillna("=").replace("", "=").isin(["=", "<", "<="])
            & (pd.to_numeric(func_df["Standard_Value_nM"], errors="coerce") <= BINDER_CUTOFF_NM)
        )
        func_df["sup_nonbinder"] = (
            pd.to_numeric(func_df["Standard_Value_nM"], errors="coerce").notna()
            & func_df["Standard_relation"].fillna("=").replace("", "=").isin(["=", ">", ">="])
            & (pd.to_numeric(func_df["Standard_Value_nM"], errors="coerce") >= NONBINDER_CUTOFF_NM)
        )
        func_df["Source"] = "ChEMBL_functional"
        func_slim = func_df[["Ligand_key", "Protein_gene", "sup_binder", "sup_nonbinder",
                              "Canonical_SMILES", "Ligand_ChEMBL_ID", "Source"]].copy()
        n_new_neg = int(func_df["sup_nonbinder"].sum())
        n_new_pos = int(func_df["sup_binder"].sum())
        print(f"  {n_new_pos} binder-supporting, {n_new_neg} non-binder-supporting record(s) from functional assays.")

    combined = pd.concat([v2_ev_slim, pdb_slim, pubchem_slim, func_slim], ignore_index=True, sort=False)
    print(f"\nCombined evidence across all 5 sources: {len(combined)} record(s).")

    pair_flags = combined.groupby(["Ligand_key", "Protein_gene"])[["sup_binder", "sup_nonbinder"]].any().reset_index()
    pair_flags["Vote"] = pd.Series(["N/A"] * len(pair_flags), dtype="object", index=pair_flags.index)
    pair_flags.loc[pair_flags["sup_binder"] & ~pair_flags["sup_nonbinder"], "Vote"] = 1
    pair_flags.loc[~pair_flags["sup_binder"] & pair_flags["sup_nonbinder"], "Vote"] = 0
    pair_flags.loc[pair_flags["sup_binder"] & pair_flags["sup_nonbinder"], "Vote"] = "conflict"

    vc = pair_flags["Vote"].value_counts(dropna=False)
    print(f"\nPair-level classification across all 5 sources:")
    print(vc.to_string())

    conflicts_df = pair_flags[pair_flags["Vote"] == "conflict"][["Ligand_key", "Protein_gene"]].copy()
    print(f"{len(conflicts_df)} (ligand, protein) pair(s) flagged as conflicts.")

    ligand_id_map = combined.groupby("Ligand_key").agg(
        Canonical_SMILES=("Canonical_SMILES", lambda s: next((x for x in s if x), None)),
        ChEMBL_IDs=("Ligand_ChEMBL_ID", _clean_join) if "Ligand_ChEMBL_ID" in combined.columns else ("Ligand_key", lambda s: ""),
        BindingDB_IDs=("Ligand_BindingDB_ID", _clean_join) if "Ligand_BindingDB_ID" in combined.columns else ("Ligand_key", lambda s: ""),
        Sources=("Source", lambda s: "; ".join(sorted(set(s)))),
    ).reset_index().rename(columns={"Ligand_key": "Ligand_identity_key"})
    print(f"\n{len(ligand_id_map)} unique ligand(s) total across all sources.")

    pair_flags["Vote_out"] = pair_flags["Vote"].where(pair_flags["Vote"] != "conflict", "N/A")
    wide = pair_flags.pivot(index="Ligand_key", columns="Protein_gene", values="Vote_out")
    wide = wide.reindex(columns=all_protein_genes)
    wide = wide.where(wide.notna(), "N/A")

    ligand_matrix = ligand_id_map.set_index("Ligand_identity_key").join(wide).reset_index()
    print(f"Final Ligand_matrix: {len(ligand_matrix)} ligand rows x {len(all_protein_genes)} protein columns.")

    v4_binders = int(vc.get(1, 0))
    v4_nonbinders = int(vc.get(0, 0))

    import datetime
    original_readme_text = "\n".join("".join(str(c) for c in r if c is not None) for r in readme_rows)
    note = f"""

V4 UPDATE ({datetime.datetime.now(datetime.timezone.utc).isoformat()}) -- ChEMBL functional assays added
Targeted the 67 proteins in v3 with 100% binder / 0% non-binder evidence. ChEMBL's
binding-assay-only restriction (assay_type=B) was broadened to also include functional
assays (assay_type=F) for the 43 of those 67 with a resolvable ChEMBL SINGLE PROTEIN
target -- the other 24 have no ChEMBL target and are unaffected by this step.
Same numeric cutoff as v2/v3 (<=1000nM binder, >=10000nM non-binder, Ki/Kd/IC50/EC50/ED50 only).
New whole-matrix totals: {v4_binders} binders, {v4_nonbinders} non-binders, {len(conflicts_df)} conflicts.
v3 file left untouched; this is a separate v4 file.
"""
    full_readme = original_readme_text + note

    tmp_path = Path(tempfile.gettempdir()) / OUTPUT_XLSX.name
    print(f"\nWriting to local temp path first: {tmp_path}...")
    with pd.ExcelWriter(tmp_path, engine="openpyxl") as writer:
        pd.DataFrame({"README": full_readme.split("\n")}).to_excel(writer, sheet_name="README", index=False, header=False)
        ligand_matrix.to_excel(writer, sheet_name="Ligand_matrix", index=False)
        conflicts_df.to_excel(writer, sheet_name="Conflicts", index=False)
        resolution_df.to_excel(writer, sheet_name="ChEMBL_target_resolution", index=False)
        pd.DataFrame(safety_rows, columns=safety_header).to_excel(writer, sheet_name="Safety_ceiling_hits", index=False)

    print(f"Copying into {OUTPUT_XLSX}...")
    shutil.copy2(tmp_path, OUTPUT_XLSX)
    tmp_path.unlink()

    print(f"\nDONE. Wrote {OUTPUT_XLSX.name}.")
    print(f"Totals: {v4_binders} binders, {v4_nonbinders} non-binders, {len(conflicts_df)} conflicts, "
          f"{int(vc.get('N/A', 0))} N/A.")


if __name__ == "__main__":
    main()

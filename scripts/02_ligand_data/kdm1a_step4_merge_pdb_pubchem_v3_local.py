#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- STEP 4: merge PDB + PubChem into a v3 file
#
# One-time setup in Terminal:
#     pip3 install pandas numpy rdkit openpyxl python-calamine
#
# Run from the SAME folder as Step 3, which must also already contain
# KDM1A_ligand_binding_matrix_v2.xlsx (from Step 2):
#     python3 kdm1a_step4_merge_pdb_pubchem_v3_local.py
#
# Folds Step 3's two new sources into v2's already-numeric-cutoff-
# classified evidence, using the SAME "positive beats negative beats
# N/A, both = conflict" aggregation as Step 2 -- just with two new
# kinds of positive/negative signal added in:
#
#   PDB          : any co-crystallized structure = supports BINDER.
#                  (No negative signal -- a protein simply never
#                  having been crystallized with a given compound
#                  doesn't mean it doesn't bind, so PDB never
#                  contributes a 0.)
#   PubChem       : explicit "Active" outcome = supports BINDER.
#                  explicit "Inactive" outcome = supports NON-BINDER.
#                  ("Inconclusive" outcomes were already dropped in
#                  Step 3 and never reached this file.)
#   ChEMBL/BindingDB (carried over from v2, already numeric-cutoff
#                  classified) : unchanged from Step 2's rule.
#
# Writes KDM1A_ligand_binding_matrix_v3.xlsx. v2 is left untouched.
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
OUTPUT_XLSX = BASE_DIR / "KDM1A_ligand_binding_matrix_v3.xlsx"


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

    pdb_path = GAPFILL_DIR / "step3_pdb_evidence.csv"
    pubchem_path = GAPFILL_DIR / "step3_pubchem_evidence.csv"
    if not pdb_path.exists() and not pubchem_path.exists():
        raise SystemExit("No Step 3 evidence files found -- run kdm1a_step3_pdb_pubchem_fetch_local.py first.")

    print("=" * 70)
    print("Loading v2 workbook...")
    print("=" * 70)
    wb = CalamineWorkbook.from_path(str(V2_XLSX))

    ev_data = wb.get_sheet_by_name("Evidence_detail").to_python()
    ev_header, ev_rows = ev_data[0], ev_data[1:]
    v2_evidence = pd.DataFrame(ev_rows, columns=ev_header)
    print(f"Loaded v2 Evidence_detail: {len(v2_evidence)} rows (already numeric-cutoff classified).")

    res_data = wb.get_sheet_by_name("ChEMBL_target_resolution").to_python()
    res_header, res_rows = res_data[0], res_data[1:]
    resolution_df = pd.DataFrame(res_rows, columns=res_header)
    all_protein_genes = resolution_df["Protein_gene"].tolist()

    safety_data = wb.get_sheet_by_name("Safety_ceiling_hits").to_python()
    safety_header, safety_rows = safety_data[0], safety_data[1:]
    readme_rows = wb.get_sheet_by_name("README").to_python()

    # ---- v2's existing Evidence_detail already has Standard_Value_nM + a threshold-derived
    # sup_binder/sup_nonbinder -- recompute those two flags the same way Step 2 did ----
    v2_evidence["sup_binder"] = (
        pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce").notna()
        & v2_evidence["Standard_relation"].fillna("=").replace("", "=").isin(["=", "<", "<="])
        & (pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce") <= 1000)
    )
    v2_evidence["sup_nonbinder"] = (
        pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce").notna()
        & v2_evidence["Standard_relation"].fillna("=").replace("", "=").isin(["=", ">", ">="])
        & (pd.to_numeric(v2_evidence["Standard_Value_nM"], errors="coerce") >= 10000)
    )
    v2_ev_slim = v2_evidence[["Ligand_key", "Protein_gene", "sup_binder", "sup_nonbinder",
                               "Canonical_SMILES", "Ligand_ChEMBL_ID", "Ligand_BindingDB_ID"]].copy()
    v2_ev_slim["Source"] = "ChEMBL/BindingDB"

    # ---- PDB: every co-crystallized ligand supports BINDER, never non-binder ----
    pdb_slim = pd.DataFrame()
    if pdb_path.exists():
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
        print(f"  {pdb_df['Ligand_key'].notna().sum()} record(s) with a usable ligand identity.")

    # ---- PubChem: Active -> supports binder, Inactive -> supports non-binder ----
    pubchem_slim = pd.DataFrame()
    if pubchem_path.exists():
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
        print(f"  {pubchem_df['Ligand_key'].notna().sum()} record(s) with a usable ligand identity "
              f"(active={pubchem_df['sup_binder'].sum()}, inactive={pubchem_df['sup_nonbinder'].sum()}).")

    combined = pd.concat([v2_ev_slim, pdb_slim, pubchem_slim], ignore_index=True, sort=False)
    print(f"\nCombined evidence across all 4 sources: {len(combined)} record(s).")

    pair_flags = combined.groupby(["Ligand_key", "Protein_gene"])[["sup_binder", "sup_nonbinder"]].any().reset_index()
    pair_flags["Vote"] = pd.Series(["N/A"] * len(pair_flags), dtype="object", index=pair_flags.index)
    pair_flags.loc[pair_flags["sup_binder"] & ~pair_flags["sup_nonbinder"], "Vote"] = 1
    pair_flags.loc[~pair_flags["sup_binder"] & pair_flags["sup_nonbinder"], "Vote"] = 0
    pair_flags.loc[pair_flags["sup_binder"] & pair_flags["sup_nonbinder"], "Vote"] = "conflict"

    vc = pair_flags["Vote"].value_counts(dropna=False)
    print(f"\nPair-level classification across all 4 sources:")
    print(vc.to_string())

    conflicts_df = pair_flags[pair_flags["Vote"] == "conflict"][["Ligand_key", "Protein_gene"]].copy()
    print(f"{len(conflicts_df)} (ligand, protein) pair(s) flagged as conflicts.")

    # ---- Build unique-ligand identity map ----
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

    v3_binders = int((vc.get(1, 0)))
    v3_nonbinders = int((vc.get(0, 0)))

    import datetime
    original_readme_text = "\n".join("".join(str(c) for c in r if c is not None) for r in readme_rows)
    note = f"""

V3 UPDATE ({datetime.datetime.now(datetime.timezone.utc).isoformat()}) -- PDB + PubChem added
Folded in two new sources for the 193 proteins that still had < 5 classified ligands in v2:
  - PDB: co-crystallized ligands (from solved structures) count as binders. ~40 common
    crystallization additives (glycerol, PEG, buffer ions, etc.) were filtered out first.
  - PubChem BioAssay: explicit Active/Inactive HTS screening outcomes.
  - UniProt gene->accession mapping was independently re-verified for all 193 genes first
    (same synonym-aware logic that fixed the MIF/AMH collision earlier in this project) --
    see gapfill_intermediate/step3_uniprot_reverify.csv for any corrections made.
New whole-matrix totals: {v3_binders} binders, {v3_nonbinders} non-binders, {len(conflicts_df)} conflicts.
v2 file left untouched; this is a separate v3 file.
"""
    full_readme = original_readme_text + note

    # Write to a genuinely-local temp path first, then copy into the (likely iCloud-synced)
    # destination folder as one fast file-copy. Writing an .xlsx directly onto an iCloud Drive
    # path can hang/timeout partway through openpyxl's zipfile.close() (seek on a cloud-backed
    # file handle) -- that's what crashed the previous run with
    # "TimeoutError: [Errno 60] Operation timed out" after a 25MB partial file was left behind.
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
    print(f"Totals: {v3_binders} binders, {v3_nonbinders} non-binders, {len(conflicts_df)} conflicts, "
          f"{int(vc.get('N/A',0))} N/A.")
    print("\nNote: Evidence_detail (full raw record list) wasn't rebuilt in v3 to keep this fast -- "
          "it's the same as v2 plus the new PDB/PubChem raw files in gapfill_intermediate/ if you need to inspect those directly.")


if __name__ == "__main__":
    main()

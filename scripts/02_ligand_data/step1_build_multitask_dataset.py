#!/usr/bin/env python3
# ============================================================
# MULTI-TARGET LIGAND MATRIX -- STEP 1: build chemprop-ready multi-task dataset
#
# One-time setup in Terminal:
#     pip3 install pandas rdkit
#
# Run from the folder containing your long-format file
# (columns: UniProt, SMILES, pActivity, binder):
#     python3 step1_build_multitask_dataset.py --input "merged_output (1).xls"
#
# WHY THIS EXISTS
# ---------------
# Your raw file is "long" format: one row per (protein, molecule) pair,
# 428,013 rows across 1,721 UniProt targets and 293,396 unique molecules.
# Chemprop's multi-task mode needs "wide" format instead: one row per
# molecule, one column per protein, with a 0/1 (binder/non-binder) or a
# blank cell if that protein was never tested against that molecule.
# Chemprop automatically ignores (loss-masks) blank cells during
# training, so you don't need every molecule tested against every
# protein -- sparse coverage is expected and handled natively.
#
# This script also canonicalizes every SMILES with RDKit before
# pivoting. Two different-looking SMILES strings can represent the same
# molecule (e.g. written with atoms in a different order) -- if we
# pivoted on the raw SMILES text, the same real molecule could get
# split across two rows. Canonicalizing first prevents that, and this
# script reports how many rows that merge affected.
#
# OUTPUTS (written next to the input file):
#   chemeleon_multitask_dataset.csv   -- wide format, ready for chemprop
#   multitask_target_columns.txt      -- list of the 1,721 UniProt column names
#   multitask_build_summary.csv       -- one-row QC summary (counts, conflicts dropped)
# ============================================================

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")


def canonicalize(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, canonical=True)


def has_valid_scaffold(smi):
    # chemprop's SCAFFOLD_BALANCED split calls RDKit's Murcko scaffold extraction on
    # every molecule (via the astartes library, which calls it with
    # includeChirality=True specifically). A small number of real-world SMILES parse
    # fine under basic MolFromSmiles but encode a malformed/self-contradictory bond
    # stereo pattern that crashes RDKit's canonicalizer specifically during scaffold
    # extraction (a "Pre-condition Violation: bad bond stereo" RuntimeError). Testing
    # BOTH the chirality-aware and plain variant here, at dataset-build time, is much
    # cheaper than discovering either failure mode partway through a GPU training job.
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return False
    try:
        MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=True)
        return True
    except Exception:
        return False


def build(input_path: Path, output_dir: Path):
    print("=" * 70)
    print(f"Loading {input_path.name}...")
    print("=" * 70)
    df = pd.read_csv(input_path)
    required = {"UniProt", "SMILES", "binder"}
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"Input file is missing expected column(s): {missing}")

    n_raw = len(df)
    print(f"  {n_raw} raw (protein, molecule) rows, {df.UniProt.nunique()} unique UniProt targets, "
          f"{df.SMILES.nunique()} unique raw SMILES strings.")

    print("\nCanonicalizing SMILES with RDKit (this takes a minute or two for ~300k molecules)...")
    unique_raw_smiles = df["SMILES"].dropna().unique()
    canon_cache = {smi: canonicalize(smi) for smi in unique_raw_smiles}
    df["canonical_smiles"] = df["SMILES"].map(canon_cache)

    n_unparseable = df["canonical_smiles"].isna().sum()
    if n_unparseable:
        print(f"  Dropping {n_unparseable} row(s) whose SMILES RDKit could not parse.")
    df = df.dropna(subset=["canonical_smiles"]).copy()

    n_canon_unique = df["canonical_smiles"].nunique()
    n_raw_unique = df["SMILES"].nunique()
    print(f"  {n_raw_unique} unique raw SMILES collapsed to {n_canon_unique} unique canonical molecules "
          f"({n_raw_unique - n_canon_unique} were duplicate spellings of an already-seen molecule).")

    print("\nChecking every molecule can survive scaffold extraction (needed for chemprop's "
          "SCAFFOLD_BALANCED split)...")
    unique_canon = df["canonical_smiles"].unique()
    scaffold_ok_cache = {smi: has_valid_scaffold(smi) for smi in unique_canon}
    df["scaffold_ok"] = df["canonical_smiles"].map(scaffold_ok_cache)
    n_bad_scaffold_mols = sum(not ok for ok in scaffold_ok_cache.values())
    if n_bad_scaffold_mols:
        n_bad_scaffold_rows = int((~df["scaffold_ok"]).sum())
        print(f"  Dropping {n_bad_scaffold_mols} molecule(s) ({n_bad_scaffold_rows} row(s)) with malformed "
              f"bond stereochemistry that crashes RDKit's scaffold extraction -- these are real "
              f"structural-encoding errors in the source data, not a script bug.")
        bad_smiles = [smi for smi, ok in scaffold_ok_cache.items() if not ok]
        pd.DataFrame({"canonical_smiles": bad_smiles}).to_csv(
            output_dir / "multitask_dropped_bad_scaffold.csv", index=False)
        df = df.loc[df["scaffold_ok"]].copy()
    else:
        print("  All molecules have a valid scaffold -- clean.")
    df = df.drop(columns=["scaffold_ok"])

    # After canonicalizing, check whether any (canonical_smiles, UniProt) pair now has
    # conflicting binder labels (e.g. two raw SMILES spellings of the same molecule, one
    # marked binder and one non-binder, for the same protein). Real conflicts get dropped
    # and reported rather than silently resolved one way or the other.
    grp = df.groupby(["canonical_smiles", "UniProt"])["binder"]
    conflict_mask = grp.transform("nunique") > 1
    n_conflicts = int(conflict_mask.sum())
    if n_conflicts:
        print(f"  Found {n_conflicts} row(s) with conflicting binder labels after canonicalization "
              f"(same real molecule + same protein, one binder=1 row and one binder=0 row) -- dropping these.")
        conflict_pairs = df.loc[conflict_mask, ["canonical_smiles", "UniProt"]].drop_duplicates()
        conflict_pairs.to_csv(output_dir / "multitask_dropped_conflicts.csv", index=False)
        df = df.loc[~conflict_mask].copy()
    else:
        print("  No conflicting binder labels after canonicalization -- clean.")

    # Stream the wide table out row-by-row instead of building one giant dense pandas
    # pivot in memory. A dense 293k-molecule x 1721-protein matrix is ~4GB of floats alone
    # -- fine on a workstation, but easy to OOM on a constrained machine (e.g. a login node
    # with a per-user memory cap). This streaming approach never holds more than one
    # molecule's row in memory at a time, so it scales to any dataset size.
    print("\nBuilding sparse per-molecule lookup...")
    target_cols = sorted(df["UniProt"].unique().tolist())
    mol_order = []
    seen_mol = set()
    mol_data = defaultdict(dict)  # canonical_smiles -> {UniProt: binder}
    for smi, prot, binder in zip(df["canonical_smiles"], df["UniProt"], df["binder"]):
        if smi not in seen_mol:
            seen_mol.add(smi)
            mol_order.append(smi)
        mol_data[smi][prot] = binder

    print(f"Writing wide table for {len(mol_order)} molecules x {len(target_cols)} protein targets...")
    out_csv = output_dir / "chemeleon_multitask_dataset.csv"
    with open(out_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["smiles"] + target_cols)
        for smi in mol_order:
            row_data = mol_data[smi]
            writer.writerow([smi] + [row_data.get(t, "") for t in target_cols])

    cols_txt = output_dir / "multitask_target_columns.txt"
    cols_txt.write_text("\n".join(target_cols) + "\n")

    n_binder = int((df["binder"] == 1).sum())
    n_nonbinder = int((df["binder"] == 0).sum())
    n_molecules = len(mol_order)
    n_targets = len(target_cols)
    pct_filled = round(100 * len(df) / (n_molecules * n_targets), 3)
    summary = pd.DataFrame([{
        "raw_rows": n_raw,
        "rows_unparseable_smiles_dropped": int(n_unparseable),
        "molecules_bad_scaffold_dropped": n_bad_scaffold_mols,
        "rows_conflict_dropped": n_conflicts,
        "final_pairs_kept": len(df),
        "final_binder_pairs": n_binder,
        "final_nonbinder_pairs": n_nonbinder,
        "n_molecules": n_molecules,
        "n_protein_targets": n_targets,
        "sparsity_pct_filled": pct_filled,
    }])
    summary.to_csv(output_dir / "multitask_build_summary.csv", index=False)

    print(f"\nDONE.")
    print(f"  Wrote {out_csv.name}: {n_molecules} molecules x {n_targets} protein target columns.")
    print(f"  Wrote {cols_txt.name} ({n_targets} UniProt IDs).")
    print(f"  Table is {pct_filled}% filled -- the rest is blank and will be loss-masked by chemprop automatically.")
    print(summary.to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="Path to the long-format CSV (UniProt, SMILES, pActivity, binder)")
    ap.add_argument("--output-dir", default=None, help="Where to write outputs (defaults to same folder as --input)")
    args = ap.parse_args()

    input_path = Path(args.input)
    if not input_path.exists():
        raise SystemExit(f"Can't find {input_path}")
    output_dir = Path(args.output_dir) if args.output_dir else input_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    build(input_path, output_dir)


if __name__ == "__main__":
    main()

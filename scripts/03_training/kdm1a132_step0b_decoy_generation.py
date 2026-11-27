#!/usr/bin/env python3
# ============================================================
# KDM1A 132-PROTEIN IMBALANCE COMPARISON -- STEP 0b
# PROPERTY-MATCHED DECOY GENERATION (DUD-E style) for the 67 proteins that
# have ZERO real non-binder measurements anywhere in ChEMBL/BindingDB/PDB.
#
# THIS IS NOT REAL DATA. These are synthetic "presumed non-binder" labels:
# for each known real binder of a zero-negative protein, we pick decoy
# molecules from the rest of the compound library that (a) have similar
# bulk physicochemical properties (molecular weight, LogP, H-bond donors/
# acceptors, rotatable bonds, aromatic ring count -- the standard DUD-E
# criteria) so a model can't cheat by learning "big vs small" instead of
# real binding chemistry, but (b) are structurally DISSIMILAR (low Morgan
# fingerprint Tanimoto similarity) from the real binder, so they're
# unlikely to be false negatives (an unrecognized real binder).
#
# OUTPUT: kdm1a132_decoy_labels.csv -- one row per (protein, decoy SMILES)
# presumed-negative assignment, kept in ITS OWN file, never silently merged
# into KDM1A_132proteins_training_matrix.csv. Any downstream use of this
# must be run and reported as a SEPARATE tier from the real-data-only
# results (per Marina's "both, reported as separate labeled tiers" decision).
#
# LIMITATION, STATED PLAINLY: a decoy is an assumption, not a measurement.
# Standard practice in virtual screening (this is literally how DUD-E/DEKOIS
# benchmark sets are built), but it can never be treated as equivalent to a
# real assay result. Any model performance number computed against decoy
# labels should always be reported next to (not instead of) the real-data
# number for the same protein where one exists.
# ============================================================

import csv
import random
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem import AllChem
from rdkit import DataStructs

RDLogger.DisableLog("rdApp.*")

INPUT_MATRIX = "KDM1A_132proteins_training_matrix.csv"
OUT_PATH = Path("kdm1a132_decoy_labels.csv")
META_COLS = {"Ligand_identity_key", "Canonical_SMILES", "ChEMBL_IDs", "BindingDB_IDs", "Sources"}

N_DECOYS_PER_BINDER = 10
MAX_TANIMOTO_SIMILARITY = 0.40   # decoy must be BELOW this similarity to the binder
PROP_TOLERANCES = dict(mw=30.0, logp=1.0, hbd=1, hba=2, rotb=2, aromatic_rings=1)
SEED = 0


def compute_props(mol):
    return dict(
        mw=Descriptors.MolWt(mol),
        logp=Descriptors.MolLogP(mol),
        hbd=rdMolDescriptors.CalcNumHBD(mol),
        hba=rdMolDescriptors.CalcNumHBA(mol),
        rotb=rdMolDescriptors.CalcNumRotatableBonds(mol),
        aromatic_rings=rdMolDescriptors.CalcNumAromaticRings(mol),
    )


def props_match(p1, p2, tol):
    return (
        abs(p1["mw"] - p2["mw"]) <= tol["mw"]
        and abs(p1["logp"] - p2["logp"]) <= tol["logp"]
        and abs(p1["hbd"] - p2["hbd"]) <= tol["hbd"]
        and abs(p1["hba"] - p2["hba"]) <= tol["hba"]
        and abs(p1["rotb"] - p2["rotb"]) <= tol["rotb"]
        and abs(p1["aromatic_rings"] - p2["aromatic_rings"]) <= tol["aromatic_rings"]
    )


def main():
    rng = random.Random(SEED)

    with open(INPUT_MATRIX) as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        task_cols = [c for c in reader.fieldnames if c not in META_COLS]

    pos = defaultdict(int)
    neg = defaultdict(int)
    for r in rows:
        for t in task_cols:
            v = r[t]
            if v == "1":
                pos[t] += 1
            elif v == "0":
                neg[t] += 1

    zero_neg_tasks = [t for t in task_cols if pos[t] > 0 and neg[t] == 0]
    print(f"{len(zero_neg_tasks)} zero-negative proteins targeted for decoy generation.")

    # ---- Precompute mol/fp/props for every unique ligand in the library (the decoy POOL) ----
    print("Parsing all ligands and computing descriptors + fingerprints (decoy pool)...")
    pool = []  # list of dicts: smiles, mol, fp, props, positive_for (set of task names)
    positive_for = defaultdict(set)  # smiles -> set of protein names it's a REAL positive for
    for r in rows:
        smi = r["Canonical_SMILES"]
        if not smi:
            continue
        for t in task_cols:
            if r[t] == "1":
                positive_for[smi].add(t)

    seen_smiles = set()
    for r in rows:
        smi = r["Canonical_SMILES"]
        if not smi or smi in seen_smiles:
            continue
        seen_smiles.add(smi)
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            props = compute_props(mol)
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
        except Exception:
            continue
        pool.append(dict(smiles=smi, mol=mol, fp=fp, props=props))
    print(f"Decoy pool: {len(pool)} unique, RDKit-parseable ligands.")

    # ---- For each zero-negative protein, generate decoys from its real binders ----
    out_rows = []
    for task in zero_neg_tasks:
        binder_smiles = [r["Canonical_SMILES"] for r in rows if r[task] == "1" and r["Canonical_SMILES"]]
        binder_smiles = list(dict.fromkeys(binder_smiles))  # dedupe, preserve order
        chosen_decoys = set()
        for b_smi in binder_smiles:
            b_mol = Chem.MolFromSmiles(b_smi)
            if b_mol is None:
                continue
            try:
                b_props = compute_props(b_mol)
                b_fp = AllChem.GetMorganFingerprintAsBitVect(b_mol, radius=2, nBits=2048)
            except Exception:
                continue

            candidates = []
            for entry in pool:
                cand_smi = entry["smiles"]
                if cand_smi == b_smi or cand_smi in chosen_decoys:
                    continue
                if task in positive_for.get(cand_smi, set()):
                    continue  # never use a real positive for THIS protein as its own decoy
                if not props_match(b_props, entry["props"], PROP_TOLERANCES):
                    continue
                sim = DataStructs.TanimotoSimilarity(b_fp, entry["fp"])
                if sim >= MAX_TANIMOTO_SIMILARITY:
                    continue
                candidates.append((sim, cand_smi))

            candidates.sort(key=lambda x: x[0])  # prefer the LEAST similar matches first
            picked = [c[1] for c in candidates[: N_DECOYS_PER_BINDER * 3]]
            rng.shuffle(picked)
            picked = picked[:N_DECOYS_PER_BINDER]
            for smi in picked:
                chosen_decoys.add(smi)
                out_rows.append(dict(
                    protein=task,
                    decoy_smiles=smi,
                    matched_to_binder_smiles=b_smi,
                    presumed_label=0,
                    method="property_matched_decoy_DUDE_style",
                ))

        n_binders = len(binder_smiles)
        n_decoys = len(chosen_decoys)
        print(f"  {task}: {n_binders} real binder(s) -> {n_decoys} presumed-negative decoys "
              f"({'OK' if n_decoys > 0 else 'NO DECOYS FOUND -- too few property-matched, dissimilar candidates'})")

    with open(OUT_PATH, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["protein", "decoy_smiles", "matched_to_binder_smiles",
                                            "presumed_label", "method"])
        w.writeheader()
        w.writerows(out_rows)

    covered = len(set(r["protein"] for r in out_rows))
    print(f"\nWrote {OUT_PATH}: {len(out_rows)} presumed-negative decoy assignments "
          f"across {covered}/{len(zero_neg_tasks)} zero-negative proteins.")
    print(f"Combined with the {sum(1 for t in task_cols if pos[t]>0 and neg[t]>0)} proteins that "
          f"already have real data on both sides, the DECOY-AUGMENTED tier would cover "
          f"{covered + sum(1 for t in task_cols if pos[t]>0 and neg[t]>0)}/132 proteins total.")
    print("\nREMINDER: this file is a separate, clearly-labeled synthetic tier. It must never be "
          "silently merged into KDM1A_132proteins_training_matrix.csv or reported as real assay data.")


if __name__ == "__main__":
    main()

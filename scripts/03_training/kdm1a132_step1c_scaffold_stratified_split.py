#!/usr/bin/env python3
# ============================================================
# KDM1A 132-PROTEIN IMBALANCE COMPARISON -- STEP 1c
# SCAFFOLD-GROUPED + MULTI-TASK STRATIFIED SPLIT
#
# Replaces chemprop's plain SCAFFOLD_BALANCED split (which prevents chemical
# leakage but has no idea 132 per-task labels even exist) with a split that
# does BOTH at once:
#
#   1. GROUPING (no chemical leakage): every ligand is assigned a Bemis-Murcko
#      scaffold. All ligands sharing a scaffold are treated as one atomic
#      unit -- an entire scaffold group goes to train, val, OR test, never
#      split across two of them. This is exactly what SCAFFOLD_BALANCED was
#      protecting against, and it's preserved exactly.
#
#   2. STRATIFICATION (class balance per task): instead of assigning scaffold
#      groups to splits by size alone, groups are assigned by an iterative
#      algorithm (Sechidis et al. 2011 "iterative stratification", adapted
#      here to operate on GROUPS of ligands rather than individual ligands --
#      each group's label footprint is the union/count of its members'
#      labels across all 132 tasks). At each step it finds the (task, class)
#      combination that is currently HARDEST to satisfy (fewest remaining
#      scaffold groups contain it at all), and assigns the best-matching
#      remaining group to whichever split most needs that label to hit its
#      target proportion (70/15/15 by row count). This maximizes how many of
#      the 132 tasks end up with both a positive AND a negative example in
#      val (and test), without ever breaking up a scaffold.
#
# WHY NOT PLAIN RANDOM/ITERATIVE STRATIFICATION (no grouping): would leak
# near-identical molecules across train/val/test, inflating validation
# metrics. WHY NOT PLAIN SCAFFOLD_BALANCED (no stratification): confirmed via
# the current locked split that only 29/132 tasks end up scoreable in val --
# most of the 132 tasks have too few total ligands for a size-only split to
# reliably land at least one of each class in every split.
#
# HONESTY NOTE: this is a self-contained, from-scratch implementation (no
# external stratification library used), tested against the REAL
# 132-protein matrix below. It is a genuine best-effort optimization, not a
# guarantee -- 61/132 proteins still have only 1-2 total binders in the
# ENTIRE dataset, so no split algorithm, however clever, can put a positive
# in both val and test for those (there's only 1-2 to go around). Read the
# printed report below for exactly how many tasks this does and doesn't fix.
# ============================================================

import csv
import heapq
import json
import sys
from collections import defaultdict
from pathlib import Path

from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

INPUT_MATRIX = "KDM1A_132proteins_training_matrix.csv"
OUT_DIR = Path(".")
SPLIT_RATIOS = {"train": 0.70, "val": 0.15, "test": 0.15}
META_COLS = ["Ligand_identity_key", "Canonical_SMILES", "ChEMBL_IDs", "BindingDB_IDs", "Sources"]
RNG_SEED = 0


def get_scaffold(smiles):
    """Bemis-Murcko generic scaffold. Falls back to the raw SMILES itself
    (i.e. its own singleton group) if RDKit can't parse it or it has no
    ring system (linear molecules have no Murcko scaffold by definition)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return f"__unparsable__:{smiles}"
    try:
        scaffold = MurckoScaffold.GetScaffoldForMol(mol)
        scaffold_smiles = Chem.MolToSmiles(scaffold)
        if not scaffold_smiles:
            return f"__no_ring__:{smiles}"
        return scaffold_smiles
    except Exception:
        return f"__scaffold_error__:{smiles}"


def load_matrix(path):
    with open(path) as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fieldnames = reader.fieldnames
    task_cols = [c for c in fieldnames if c not in META_COLS]
    return rows, task_cols


def build_groups(rows, task_cols):
    """Group row indices by scaffold. Return:
       groups: {scaffold_id: [row_idx, ...]}
       group_label_counts: {scaffold_id: {(task_idx, cls): count}}  cls in {0,1}
    """
    print("Computing Bemis-Murcko scaffolds for all ligands...")
    scaffold_of_row = []
    for i, row in enumerate(rows):
        smi = row["Canonical_SMILES"]
        scaffold_of_row.append(get_scaffold(smi))
        if (i + 1) % 5000 == 0:
            print(f"  {i+1}/{len(rows)} scaffolds computed...")

    groups = defaultdict(list)
    for i, scaf in enumerate(scaffold_of_row):
        groups[scaf].append(i)

    group_label_counts = {}
    for scaf, idxs in groups.items():
        counts = defaultdict(int)
        for i in idxs:
            row = rows[i]
            for t, task in enumerate(task_cols):
                v = row[task]
                if v == "1":
                    counts[(t, 1)] += 1
                elif v == "0":
                    counts[(t, 0)] += 1
        group_label_counts[scaf] = dict(counts)

    print(f"Built {len(groups)} scaffold groups from {len(rows)} ligands "
          f"(largest group: {max(len(v) for v in groups.values())} ligands, "
          f"{sum(1 for v in groups.values() if len(v) == 1)} singleton groups).")
    return groups, group_label_counts


def stratified_group_split(groups, group_label_counts, task_cols, split_ratios, seed=0):
    """Sechidis-style iterative stratification, adapted to operate on scaffold
    GROUPS instead of individual samples. Returns {scaffold_id: split_name}."""
    import random
    rng = random.Random(seed)

    scaffold_ids = list(groups.keys())
    rng.shuffle(scaffold_ids)  # tie-break order is randomized, not file order

    n_labels_total = defaultdict(int)  # (t,cls) -> total count across all groups
    label_to_groups = defaultdict(set)  # (t,cls) -> set of scaffold_ids containing it
    for scaf in scaffold_ids:
        for (t, cls), cnt in group_label_counts[scaf].items():
            n_labels_total[(t, cls)] += cnt
            label_to_groups[(t, cls)].add(scaf)

    splits = list(split_ratios.keys())
    desired_label_count = {
        split: {key: split_ratios[split] * total for key, total in n_labels_total.items()}
        for split in splits
    }
    assigned_label_count = {split: defaultdict(int) for split in splits}

    total_rows = sum(len(v) for v in groups.values())
    desired_rows = {split: split_ratios[split] * total_rows for split in splits}
    assigned_rows = {split: 0 for split in splits}

    remaining_count = {key: len(gset) for key, gset in label_to_groups.items()}
    heap = [(cnt, key) for key, cnt in remaining_count.items() if cnt > 0]
    heapq.heapify(heap)

    assignment = {}
    remaining_scaffolds = set(scaffold_ids)

    def assign_group(scaf, split):
        assignment[scaf] = split
        assigned_rows[split] += len(groups[scaf])
        for key, cnt in group_label_counts[scaf].items():
            assigned_label_count[split][key] += cnt
        remaining_scaffolds.discard(scaf)

    n_processed = 0
    while heap:
        cnt, key = heapq.heappop(heap)
        if key not in remaining_count or remaining_count[key] != cnt or cnt == 0:
            continue  # stale heap entry (lazy deletion) or already exhausted
        candidates = [s for s in label_to_groups[key] if s in remaining_scaffolds]
        if not candidates:
            remaining_count[key] = 0
            continue
        # pick the candidate contributing the MOST to this (task,class) label,
        # tie-break by total group size (bigger groups placed earlier = more stable)
        candidates.sort(
            key=lambda s: (group_label_counts[s].get(key, 0), len(groups[s])),
            reverse=True,
        )
        g_pick = candidates[0]

        # choose split with largest shortfall for this label, tie-break by
        # which split is furthest below its target row count (keeps overall
        # 70/15/15 sizes close even for groups that touch many labels)
        def shortfall(split):
            return desired_label_count[split][key] - assigned_label_count[split][key]

        def row_shortfall(split):
            return desired_rows[split] - assigned_rows[split]

        best_split = max(splits, key=lambda s: (shortfall(s), row_shortfall(s)))
        assign_group(g_pick, best_split)

        # update remaining_count / heap for every label this group touched
        for k in group_label_counts[g_pick]:
            if k in label_to_groups and g_pick in label_to_groups[k]:
                remaining_count[k] = remaining_count.get(k, 1) - 1
                if remaining_count[k] > 0:
                    heapq.heappush(heap, (remaining_count[k], k))
        n_processed += 1
        if n_processed % 2000 == 0:
            print(f"  ...assigned {n_processed} groups "
                  f"({len(remaining_scaffolds)} scaffold groups remaining)")

    # Any leftover groups (no labels at all touched them, shouldn't happen
    # since every row has at least... actually rows can be all-N/A for every
    # task if scaffold has no data at all -- unlikely but handle it) go to
    # whichever split is furthest below its row-count target.
    leftover = list(remaining_scaffolds)
    if leftover:
        print(f"  {len(leftover)} scaffold groups had no labels for any task -- "
              f"assigning by row-count shortfall only.")
        rng.shuffle(leftover)
        for scaf in leftover:
            best_split = max(splits, key=lambda s: desired_rows[s] - assigned_rows[s])
            assign_group(scaf, best_split)

    return assignment, assigned_rows, assigned_label_count, n_labels_total


def report_scoreable_tasks(assignment, groups, rows, task_cols):
    """For each split, count how many tasks have >=1 positive AND >=1 negative."""
    split_task_counts = {}
    for split in ("train", "val", "test"):
        pos = defaultdict(int)
        neg = defaultdict(int)
        for scaf, sp in assignment.items():
            if sp != split:
                continue
            for i in groups[scaf]:
                row = rows[i]
                for t, task in enumerate(task_cols):
                    v = row[task]
                    if v == "1":
                        pos[t] += 1
                    elif v == "0":
                        neg[t] += 1
        scoreable = sum(1 for t in range(len(task_cols)) if pos[t] > 0 and neg[t] > 0)
        split_task_counts[split] = (scoreable, pos, neg)
    return split_task_counts


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows, task_cols = load_matrix(INPUT_MATRIX)
    print(f"Loaded {len(rows)} ligand rows x {len(task_cols)} protein tasks from {INPUT_MATRIX}.")

    groups, group_label_counts = build_groups(rows, task_cols)

    print("\nRunning scaffold-grouped multi-task iterative stratification...")
    assignment, assigned_rows, assigned_label_count, n_labels_total = stratified_group_split(
        groups, group_label_counts, task_cols, SPLIT_RATIOS, seed=RNG_SEED
    )

    total_rows = sum(len(v) for v in groups.values())
    print(f"\nRow counts by split (target 70/15/15 of {total_rows}):")
    for split in ("train", "val", "test"):
        pct = 100 * assigned_rows[split] / total_rows
        print(f"  {split}: {assigned_rows[split]} rows ({pct:.1f}%)")

    split_task_counts = report_scoreable_tasks(assignment, groups, rows, task_cols)
    print(f"\nTasks scoreable (>=1 pos AND >=1 neg present) per split, out of {len(task_cols)}:")
    for split in ("train", "val", "test"):
        scoreable, _, _ = split_task_counts[split]
        print(f"  {split}: {scoreable}/{len(task_cols)}")

    # ---- Write outputs: same shapes as step1's trainval/test/splits files ----
    scaffold_of_row = {}
    for scaf, idxs in groups.items():
        for i in idxs:
            scaffold_of_row[i] = scaf
    row_split = {i: assignment[scaffold_of_row[i]] for i in range(len(rows))}

    combined_path = OUT_DIR / "kdm1a132_combined_scafstrat.csv"
    trainval_path = OUT_DIR / "kdm1a132_trainval_scafstrat.csv"
    test_path = OUT_DIR / "kdm1a132_TEST_SET_RESERVED_scafstrat_DO_NOT_TOUCH.csv"
    splits_json_path = OUT_DIR / "kdm1a132_trainval_scafstrat_splits.json"

    with open(combined_path, "w", newline="") as f_all, \
         open(trainval_path, "w", newline="") as f_trainval, \
         open(test_path, "w", newline="") as f_test:
        w_all = csv.writer(f_all)
        w_trainval = csv.writer(f_trainval)
        w_test = csv.writer(f_test)
        header = ["smiles"] + task_cols
        w_all.writerow(header)
        w_trainval.writerow(header)
        w_test.writerow(header)
        train_idx, val_idx = [], []
        tv_row_i = 0
        for i, row in enumerate(rows):
            vals = [("" if row[t] == "N/A" else row[t]) for t in task_cols]
            out_row = [row["Canonical_SMILES"]] + vals
            w_all.writerow(out_row)
            sp = row_split[i]
            if sp == "test":
                w_test.writerow(out_row)
            else:
                w_trainval.writerow(out_row)
                if sp == "train":
                    train_idx.append(tv_row_i)
                else:
                    val_idx.append(tv_row_i)
                tv_row_i += 1

    with open(splits_json_path, "w") as f:
        json.dump([{"train": train_idx, "val": val_idx}], f)

    print(f"\nWrote:")
    print(f"  {combined_path}")
    print(f"  {trainval_path} ({len(train_idx)+len(val_idx)} rows)")
    print(f"  {test_path} ({assigned_rows['test']} rows, physically separate)")
    print(f"  {splits_json_path}")
    print("\nSTEP 1c DONE. Compare 'Tasks scoreable' above against the current locked "
          "split's 29/132 in val to see the actual improvement before deciding whether "
          "to commit to a full pipeline rerun on this split.")


if __name__ == "__main__":
    main()

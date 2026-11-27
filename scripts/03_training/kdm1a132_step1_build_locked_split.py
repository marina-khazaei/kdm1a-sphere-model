#!/usr/bin/env python3
# ============================================================
# KDM1A 132-PROTEIN IMBALANCE COMPARISON -- STEP 1
# Build the combined chemprop input file, get ONE real scaffold-balanced
# split from chemprop's own CLI machinery, then physically separate the
# test rows into their own file so no downstream script can touch them
# even by accident.
#
# Run on Sockeye (needs chemprop + CheMeleon env):
#   cd "/scratch/st-hkilgo01-1/marinakhazaei/kdm1a132_compartment"
#   "${ENV_PATH}/bin/python" kdm1a132_step1_build_locked_split.py
# ALWAYS invoke with the full python path shown above, not just `./kdm1a132_step1_build_locked_split.py`
# or `python3 ...` -- the conda env isn't activated in your shell, only this exact python binary
# has chemprop installed, and chemprop_cmd() below auto-finds the chemprop binary relative to it.
#
# WHY THIS RUNS A REAL (TINY) CHEMPROP TRAIN JOB
# ------------------------------------------------
# Chemprop v2's scaffold-balanced splitter (chemprop.data.make_split_indices)
# is an internal function whose exact return shape changed across versions
# (its own docs say so) -- I can't verify its current shape without running
# chemprop, which I don't have access to. Rather than guess and risk an
# index-offset bug that would silently corrupt every strategy's split, this
# script goes through the REAL, version-matched, --save-smiles-splits /
# --save-data-splits code path your existing sockeye_train_chemeleon.slurm
# already uses successfully -- just with --epochs 1 so it's fast and the
# trained weights from this throwaway run are discarded. This guarantees
# the split is exactly what a real `chemprop train` run would use, not a
# reimplementation that could drift from it.
#
# WHAT THIS PRODUCES (all in OUT_DIR)
# -------------------------------------
#   kdm1a132_combined.csv                  -- full data, chemprop input format
#   kdm1a132_trainval.csv                  -- train+val rows ONLY (test rows
#                                              physically absent, not just
#                                              unindexed -- every strategy
#                                              trains against THIS file)
#   kdm1a132_trainval_splits.json          -- chemprop --splits-file JSON,
#                                              indices relative to
#                                              kdm1a132_trainval.csv, keys
#                                              "train"/"val" ONLY (no "test"
#                                              key at all -- the "never
#                                              computed" mode you asked for)
#   kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv
#                                           -- the held-out test rows, in
#                                              their own file, in their own
#                                              namespace. No strategy script
#                                              reads this. Only
#                                              step4_final_retrain_and_test.py
#                                              does, and only once.
#   kdm1a132_train_task_stats.csv          -- per-task n_pos/n_neg/pos_weight/
#                                              task_weight, computed from the
#                                              TRAIN split only (never val or
#                                              test -- avoids leaking split
#                                              composition into the weights)
#
# HONESTY NOTE: I could not verify the exact filenames --save-data-splits
# writes (chemprop's docs don't spell it out and I have no way to run
# chemprop here to check). This script searches OUT_DIR/_split_extraction/
# for CSVs after the throwaway run and prints exactly what it found before
# doing anything else -- read that printout before trusting the rest.
# ============================================================

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

# ---- CONFIG -- edit these ----
INPUT_MATRIX = "KDM1A_132proteins_training_matrix.csv"  # from your Desktop folder
OUT_DIR = Path(".")
CHEMPROP_BIN = None  # leave None to auto-resolve (see chemprop_cmd() below); only set this
                       # explicitly if that auto-resolve picks the wrong binary
SPLIT_SIZES = ("0.70", "0.15", "0.15")
DATA_SEED = "0"
OVERSAMPLE_CAP = 5

META_COLS = ["Ligand_identity_key", "Canonical_SMILES", "ChEMBL_IDs", "BindingDB_IDs", "Sources"]


def chemprop_cmd():
    """Resolve the chemprop binary. `chemprop` on bare PATH fails on Sockeye (confirmed:
    'chemprop: command not found') because the conda env isn't activated in the shell that
    launches this script -- only its python binary is used directly, e.g.
    "${ENV_PATH}/bin/python" kdm1a132_step1_build_locked_split.py. Since chemprop is installed
    in that SAME env, its binary sits right next to that python executable
    (sys.executable's directory), exactly matching how your working
    sockeye_train_chemeleon.slurm calls "${ENV_PATH}/bin/chemprop" directly. Falls back to a
    bare "chemprop" only if that resolved path doesn't actually exist."""
    if CHEMPROP_BIN:
        return [CHEMPROP_BIN]
    candidate = Path(sys.executable).parent / "chemprop"
    if candidate.exists():
        return [str(candidate)]
    print(f"WARNING: {candidate} not found; falling back to bare 'chemprop' on PATH "
          f"(this will fail the same way it just did if the env isn't activated).")
    return ["chemprop"]


def build_combined_csv(input_path, out_path):
    """Convert the raw 132-protein matrix (N/A cells) into a chemprop-format
    CSV: smiles column + 132 task columns, missing values as empty string."""
    with open(input_path) as fin, open(out_path, "w", newline="") as fout:
        reader = csv.DictReader(fin)
        task_cols = [c for c in reader.fieldnames if c not in META_COLS]
        writer = csv.writer(fout)
        writer.writerow(["smiles"] + task_cols)
        n_written, n_skipped = 0, 0
        for row in reader:
            smi = row.get("Canonical_SMILES")
            if not smi:
                n_skipped += 1
                continue
            vals = [("" if row[t] == "N/A" else row[t]) for t in task_cols]
            writer.writerow([smi] + vals)
            n_written += 1
    print(f"Wrote {out_path}: {n_written} rows, {len(task_cols)} tasks "
          f"({n_skipped} rows skipped for missing SMILES).")
    return task_cols


def run_split_extraction(combined_csv, extraction_dir):
    """Run a real, throwaway chemprop train job (--epochs 1) purely to get its
    real scaffold-balanced split written to disk. Model weights are discarded."""
    extraction_dir.mkdir(parents=True, exist_ok=True)
    cmd = chemprop_cmd() + [
        "train",
        "-i", str(combined_csv),
        "-s", "smiles",
        "-t", "classification",
        "-l", "bce",
        # NOTE: no --metrics flag at all. Confirmed via a related project's own hard-won
        # debugging on this exact chemprop+data-sparsity combination (see the "outside
        # sphere" 10-strategy job): ANY torchmetrics-based classification metric --
        # AUROC/PRC (job 12526437) AND accuracy/f1 (hit here, RuntimeError: cannot reshape
        # tensor of 0 elements -- a task with zero valid labels in some validation batch,
        # near-guaranteed with 132 sparse tasks) -- can crash chemprop's live per-batch
        # metric computation. The proven fix there was to stop computing any live
        # classification metric and rely on val_loss alone for training/early-stopping,
        # scoring PR-AUC/AUROC/MCC/F1 post-hoc from saved predictions instead (which is
        # exactly what step3 already does downstream of step2 -- nothing lost by dropping
        # --metrics here, since this run's "metrics" were never used for anything anyway).
        "--split", "SCAFFOLD_BALANCED",
        "--split-sizes", *SPLIT_SIZES,
        "--data-seed", DATA_SEED,
        "--save-smiles-splits",
        "--save-data-splits",
        "--no-cache",
        "--epochs", "2",
        "--warmup-epochs", "1",  # chemprop requires epochs STRICTLY > warmup_epochs (confirmed
                                   # via ArgumentError on Sockeye -- default warmup=2 broke our
                                   # first --epochs 1 attempt, and epochs=1/warmup=1 broke too) --
                                   # this is a discard-the-model run anyway, only the split matters
        "--patience", "1",
        "--batch-size", "64",
        "-o", str(extraction_dir),
    ]
    print("Running throwaway split-extraction job:\n  " + " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout[-3000:])
    found = sorted(p.name for p in extraction_dir.rglob("*") if p.is_file())
    split_artifacts_present = any(
        ("train" in f.lower() or "val" in f.lower() or "test" in f.lower()) and f.endswith(".csv")
        for f in found
    )
    if result.returncode != 0:
        print(result.stderr[-3000:], file=sys.stderr)
        if split_artifacts_present:
            # chemprop writes the split files during its initial data-setup phase, BEFORE
            # entering the training loop -- so a crash later (e.g. during validation) doesn't
            # necessarily mean the split itself is missing. Confirmed split-like files exist
            # in the output dir despite the nonzero exit code, so proceed with a loud warning
            # rather than discarding a perfectly good split over an unrelated training crash.
            print(f"\nWARNING: chemprop exited with code {result.returncode}, but split files "
                  f"were found in {extraction_dir} anyway -- proceeding, since this run was only "
                  f"ever used to extract the split (see stderr above for what actually crashed).")
        else:
            raise RuntimeError(
                "Split-extraction chemprop run failed AND no split files were found in "
                f"{extraction_dir} (see stderr above). Nothing downstream was written. "
                "Fix the error (check CHEMPROP_BIN path, data format) and rerun."
            )
    print(f"\nFiles chemprop wrote to {extraction_dir}:")
    for f in found:
        print("  ", f)
    return found


def locate_split_files(extraction_dir):
    """Search for the train/val/test split artifacts. Filenames from
    --save-smiles-splits / --save-data-splits weren't independently confirmed
    (see header note) -- this tries several plausible patterns and reports
    exactly what it matched so you can sanity-check before trusting it."""
    candidates = {"train": [], "val": [], "test": []}
    for p in extraction_dir.rglob("*.csv"):
        name = p.name.lower()
        for split in candidates:
            if split in name:
                candidates[split].append(p)
    print("\nMatched split files by filename:")
    for split, paths in candidates.items():
        print(f"  {split}: {[str(p) for p in paths]}")
    chosen = {}
    for split, paths in candidates.items():
        # Prefer a file with "full" or "data" in the name (whole rows) over one
        # with just "smiles" (SMILES-only) -- we need full task columns.
        full_matches = [p for p in paths if "smiles" not in p.name.lower()]
        chosen[split] = (full_matches or paths)[0] if paths else None
    missing = [k for k, v in chosen.items() if v is None]
    if missing:
        raise FileNotFoundError(
            f"Could not find split file(s) for: {missing}. Inspect the file list printed "
            f"above and fix locate_split_files()'s matching logic to point at the right files."
        )
    print("\nUsing:")
    for split, p in chosen.items():
        print(f"  {split}: {p}")
    return chosen


def read_smiles_set(path):
    """Read whichever column holds SMILES from a split artifact file."""
    with open(path) as f:
        reader = csv.DictReader(f)
        col = "smiles" if "smiles" in reader.fieldnames else reader.fieldnames[0]
        return {row[col] for row in reader}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke-test", action="store_true",
                     help="Subsample to 300 rows / 5 tasks first, to verify the whole "
                          "pipeline runs end-to-end before committing real GPU time.")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    combined_path = OUT_DIR / "kdm1a132_combined.csv"
    task_cols = build_combined_csv(INPUT_MATRIX, combined_path)

    if args.smoke_test:
        smoke_path = OUT_DIR / "kdm1a132_combined_SMOKETEST.csv"
        with open(combined_path) as fin, open(smoke_path, "w", newline="") as fout:
            reader = csv.reader(fin)
            header = next(reader)
            writer = csv.writer(fout)
            writer.writerow(header[:1] + header[1:6])  # smiles + first 5 tasks
            for i, row in enumerate(reader):
                if i >= 300:
                    break
                writer.writerow(row[:1] + row[1:6])
        combined_path = smoke_path
        print(f"SMOKE TEST MODE: using {smoke_path} (300 rows x 5 tasks)")

    extraction_dir = OUT_DIR / "_split_extraction"
    run_split_extraction(combined_path, extraction_dir)
    split_files = locate_split_files(extraction_dir)

    train_smiles = read_smiles_set(split_files["train"])
    val_smiles = read_smiles_set(split_files["val"])
    test_smiles = read_smiles_set(split_files["test"])
    overlap = (train_smiles & val_smiles) | (train_smiles & test_smiles) | (val_smiles & test_smiles)
    if overlap:
        raise RuntimeError(
            f"{len(overlap)} SMILES appear in more than one split -- something is wrong with "
            f"the split-file matching. NOT proceeding. First few: {list(overlap)[:5]}"
        )
    print(f"\nSplit sizes: train={len(train_smiles)}, val={len(val_smiles)}, test={len(test_smiles)}. "
          f"No overlap confirmed.")

    # ---- Write kdm1a132_trainval.csv (test physically absent) and the reserved test file ----
    trainval_path = OUT_DIR / "kdm1a132_trainval.csv"
    test_path = OUT_DIR / "kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv"
    train_idx, val_idx = [], []
    with open(combined_path) as fin, \
         open(trainval_path, "w", newline="") as f_trainval, \
         open(test_path, "w", newline="") as f_test:
        reader = csv.reader(fin)
        header = next(reader)
        w_trainval = csv.writer(f_trainval)
        w_test = csv.writer(f_test)
        w_trainval.writerow(header)
        w_test.writerow(header)
        row_i = 0
        for row in reader:
            smi = row[0]
            if smi in test_smiles:
                w_test.writerow(row)
            elif smi in train_smiles:
                w_trainval.writerow(row)
                train_idx.append(row_i)
                row_i += 1
            elif smi in val_smiles:
                w_trainval.writerow(row)
                val_idx.append(row_i)
                row_i += 1
            else:
                print(f"  WARNING: SMILES not in any split set, dropped: {smi[:60]}")

    splits_json = OUT_DIR / "kdm1a132_trainval_splits.json"
    with open(splits_json, "w") as f:
        json.dump([{"train": train_idx, "val": val_idx}], f)
    print(f"\nWrote {trainval_path} ({len(train_idx)+len(val_idx)} rows) and "
          f"{test_path} ({len(test_smiles)} rows, physically separate).")
    print(f"Wrote {splits_json} -- NOTE: no 'test' key at all.")

    # ---- Per-task stats from the TRAIN split only ----
    stats_path = OUT_DIR / "kdm1a132_train_task_stats.csv"
    with open(trainval_path) as f:
        reader = csv.reader(f)
        header = next(reader)
        rows = list(reader)
    train_rows = [rows[i] for i in train_idx]
    n_tasks = len(header) - 1
    pos_counts = [0] * n_tasks
    neg_counts = [0] * n_tasks
    for row in train_rows:
        for t in range(n_tasks):
            v = row[t + 1]
            if v == "1":
                pos_counts[t] += 1
            elif v == "0":
                neg_counts[t] += 1

    with open(stats_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["task", "n_pos_train", "n_neg_train", "pos_weight", "task_weight_inv_freq"])
        total_examples = sum(p + n for p, n in zip(pos_counts, neg_counts))
        for t, task in enumerate(header[1:]):
            p, n = pos_counts[t], neg_counts[t]
            pos_weight = (n / p) if p > 0 else float("nan")
            task_n = p + n
            task_weight = (total_examples / (n_tasks * task_n)) if task_n > 0 else 0.0
            w.writerow([task, p, n, f"{pos_weight:.4f}" if p > 0 else "", f"{task_weight:.4f}"])
    print(f"Wrote {stats_path}.")

    # ---- Oversampled variant (train duplicated, val untouched) ----
    build_oversampled(trainval_path, splits_json, header, train_idx, val_idx, OUT_DIR)

    print("\nSTEP 1 DONE. Read the printouts above (esp. 'Matched split files' and "
          "'Split sizes') before running step2 for real.")


def build_oversampled(trainval_path, splits_json_path, header, train_idx, val_idx, out_dir):
    """Duplicate each TRAIN row according to how rare its minority-class label is,
    capped at OVERSAMPLE_CAP. A row's oversample factor = min(CAP, max over its
    labeled tasks of majority_count/minority_count for whichever class this row
    has on that task). Val rows are never duplicated."""
    with open(trainval_path) as f:
        reader = csv.reader(f)
        _ = next(reader)
        rows = list(reader)

    train_rows = [rows[i] for i in train_idx]
    val_rows = [rows[i] for i in val_idx]
    n_tasks = len(header) - 1

    pos_counts = [0] * n_tasks
    neg_counts = [0] * n_tasks
    for row in train_rows:
        for t in range(n_tasks):
            v = row[t + 1]
            if v == "1":
                pos_counts[t] += 1
            elif v == "0":
                neg_counts[t] += 1

    def oversample_factor(row):
        factor = 1
        for t in range(n_tasks):
            v = row[t + 1]
            if v == "1" and pos_counts[t] > 0 and neg_counts[t] > 0:
                ratio = neg_counts[t] / pos_counts[t]
            elif v == "0" and pos_counts[t] > 0 and neg_counts[t] > 0:
                ratio = pos_counts[t] / neg_counts[t]
            else:
                continue
            factor = max(factor, min(OVERSAMPLE_CAP, round(ratio)))
        return factor

    out_path = out_dir / "kdm1a132_trainval_oversampled5x.csv"
    out_splits = out_dir / "kdm1a132_trainval_oversampled5x_splits.json"
    new_train_idx, new_val_idx = [], []
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["smiles"] + header[1:])
        i = 0
        for row in train_rows:
            k = oversample_factor(row)
            for _ in range(k):
                w.writerow(row)
                new_train_idx.append(i)
                i += 1
        for row in val_rows:
            w.writerow(row)
            new_val_idx.append(i)
            i += 1

    with open(out_splits, "w") as f:
        json.dump([{"train": new_train_idx, "val": new_val_idx}], f)
    print(f"Wrote {out_path} ({len(new_train_idx)} train rows, up from {len(train_rows)}, "
          f"cap={OVERSAMPLE_CAP}x) and {out_splits}.")


if __name__ == "__main__":
    main()

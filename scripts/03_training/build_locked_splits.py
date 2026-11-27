#!/usr/bin/env python3
# ============================================================
# LOCK THE TEST SET FROM THE START
#
# Precomputes ONE scaffold-balanced train/val/test split (seed=0, 70/15/15 --
# same as every run so far) and writes it as TWO artifacts:
#
#   1. <prefix>_splits_no_test.json -- a chemprop --splits-file with ONLY
#      "train" and "val" keys. Per chemprop's own docs (Training >
#      Train/Validation/Test Splits): "To train without a validation set or
#      test set, the respective key can be omitted from the JSON file."
#      Passing this file to `chemprop train --splits-file ...` means
#      chemprop never builds a test dataloader and never evaluates on test
#      AT ALL during the comparison run -- not "computed but ignored",
#      genuinely never computed. This replaces
#      `--split SCAFFOLD_BALANCED --split-sizes 0.70 0.15 0.15 --data-seed 0`
#      in every CLI-based strategy.
#
#   2. <prefix>_test_reserved.csv -- the held-out test molecules, saved
#      SEPARATELY and not given to chemprop during the comparison phase at
#      all. This is what gets used for the ONE final locked evaluation,
#      once a winning strategy is chosen and retrained at full budget.
#
# Run this ONCE per dataset (filtered_v2 and oversampled each need their own
# split, since they have different row counts/indices), before submitting
# the multi-strategy comparison job. Every strategy that uses the same
# dataset then shares the exact same train/val split -- an apples-to-apples
# comparison, not ten different random splits.
# ============================================================
import argparse
import json
from pathlib import Path

import pandas as pd
from chemprop import data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True, help="the CSV to split (e.g. chemeleon_multitask_dataset_filtered_v2.csv)")
    ap.add_argument("--output-prefix", required=True, help="e.g. filtered_v2 -> filtered_v2_splits_no_test.json")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    print(f"Loading {args.dataset} ...")
    df = pd.read_csv(args.dataset)
    target_cols = [c for c in df.columns if c != "smiles"]
    print(f"  {len(df)} rows, {len(target_cols)} targets")

    y = df[target_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    smis = df["smiles"].tolist()
    all_data = [data.MoleculeDatapoint.from_smi(smi, yi) for smi, yi in zip(smis, y)]

    print(f"Computing scaffold-balanced split (70/15/15, seed={args.seed})...")
    # FIX (found after job 12566925 crashed on this exact call in the custom
    # strategy scripts): chemprop's make_split_indices changed in v2.1+ to expect
    # a Sequence[Chem.Mol] for structure-based splits, not MoleculeDatapoint
    # objects -- confirmed via help(data.make_split_indices) on the actual
    # installed environment. MoleculeDatapoint exposes the RDKit Mol via .mol.
    mols_for_split = [dp.mol for dp in all_data]
    train_idx, val_idx, test_idx = data.make_split_indices(
        mols_for_split, "scaffold_balanced", (0.7, 0.15, 0.15), seed=args.seed
    )
    # chemprop's split functions carry a replicate dimension (outer list, one
    # entry per --num-replicates); we use the default of 1 replicate, so
    # unwrap index 0 to get the flat list of row indices.
    train_idx = list(train_idx[0]) if isinstance(train_idx[0], (list, tuple)) else list(train_idx)
    val_idx = list(val_idx[0]) if isinstance(val_idx[0], (list, tuple)) else list(val_idx)
    test_idx = list(test_idx[0]) if isinstance(test_idx[0], (list, tuple)) else list(test_idx)
    print(f"  train: {len(train_idx)}  val: {len(val_idx)}  test (reserved, not used yet): {len(test_idx)}")

    splits_no_test = [{"train": [int(i) for i in train_idx], "val": [int(i) for i in val_idx]}]
    splits_path = Path(f"{args.output_prefix}_splits_no_test.json")
    with open(splits_path, "w") as f:
        json.dump(splits_no_test, f)
    print(f"Wrote {splits_path} (train+val only -- no 'test' key, so chemprop "
          f"never builds or evaluates a test set when given this file)")

    test_reserved_path = Path(f"{args.output_prefix}_test_reserved.csv")
    df.iloc[test_idx].to_csv(test_reserved_path, index=False)
    print(f"Wrote {test_reserved_path} ({len(test_idx)} molecules, held out, untouched -- "
          f"for the ONE final locked evaluation later, not for this comparison run)")

    print("DONE.")


if __name__ == "__main__":
    main()

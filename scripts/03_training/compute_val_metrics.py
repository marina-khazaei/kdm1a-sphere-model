#!/usr/bin/env python3
# ============================================================
# POST-HOC VALIDATION SCORING -- PR-AUC (primary), AUROC, MCC, F1
#
# Why this exists: chemprop's CLI only computed accuracy/f1 during the
# comparison job (roc/prc were deliberately dropped from --metrics to avoid
# a crash: torchmetrics' AUROC/AUPRC throws IndexError on any task whose
# split has zero examples of one class). Accuracy is a bad primary metric on
# this imbalanced a dataset -- PR-AUC is what should actually decide the
# winner.
#
# This script computes PR-AUC/AUROC/MCC/F1 itself, per task, using sklearn
# (which -- unlike torchmetrics' batched implementation -- can be wrapped in
# a plain try/except per task, so one degenerate task just gets skipped and
# logged instead of crashing the whole comparison).
#
# CRITICAL: this is run against the VALIDATION split only (val_smiles.csv),
# never test_smiles.csv. Test predictions were unavoidably computed by
# `chemprop train` as a side effect (its CLI evaluates all three splits
# automatically, no way to suppress that) -- but we simply never look at
# those numbers here. Validation performance is what selects the winning
# strategy; the test set stays untouched for decision-making purposes.
#
# THRESHOLD NOTE: MCC and F1 below use a fixed 0.5 cutoff on predicted
# probability, computed only from validation data -- fine for comparing
# strategies here. If you carry a chosen strategy forward to a final locked
# test evaluation, freeze whatever threshold you're going to use (0.5, or a
# validation-optimized one) based on validation predictions BEFORE looking
# at any test prediction. Don't pick a threshold by looking at test.
#
# USAGE (after `chemprop predict` has produced a predictions CSV for the
# validation split -- see run_val_metrics_all_strategies.sh, which does
# both steps for every strategy in one pass):
#
#   python3 compute_val_metrics.py \
#       --val-smiles <run_dir>/val_smiles.csv \
#       --full-dataset <the CSV this strategy was trained on> \
#       --predictions <run_dir>/val_preds.csv \
#       --output <run_dir>/val_metrics_report.txt
# ============================================================
import argparse
import sys
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score, matthews_corrcoef, f1_score

warnings.filterwarnings("ignore")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--val-smiles", required=True, help="val_smiles.csv written by --save-smiles-splits")
    ap.add_argument("--full-dataset", required=True, help="the CSV this strategy was trained on (has true labels)")
    ap.add_argument("--predictions", required=True, help="chemprop predict output CSV (predicted probabilities)")
    ap.add_argument("--output", required=True, help="where to write the per-task + macro-average report")
    ap.add_argument("--strategy-name", default="unknown")
    args = ap.parse_args()

    val_smiles = pd.read_csv(args.val_smiles)
    smiles_col = "smiles" if "smiles" in val_smiles.columns else val_smiles.columns[0]
    val_smiles_set = set(val_smiles[smiles_col].astype(str))
    print(f"Validation split: {len(val_smiles_set)} unique molecules")

    full = pd.read_csv(args.full_dataset)
    target_cols = [c for c in full.columns if c != "smiles"]
    true_df = full[full["smiles"].astype(str).isin(val_smiles_set)].copy()
    # De-dupe by smiles -- guards against oversampled strategies where the same
    # molecule appears multiple times in the split; each molecule should only
    # count once toward the validation metric, not once per duplicate copy.
    true_df = true_df.drop_duplicates(subset="smiles", keep="first")
    print(f"True-label rows after de-dup: {len(true_df)}")

    preds = pd.read_csv(args.predictions)
    pred_smiles_col = "smiles" if "smiles" in preds.columns else preds.columns[0]
    preds = preds.drop_duplicates(subset=pred_smiles_col, keep="first")

    merged = true_df.merge(preds, left_on="smiles", right_on=pred_smiles_col, suffixes=("_true", "_pred"))
    print(f"Merged (true labels + predictions) rows: {len(merged)}")
    if len(merged) == 0:
        print("ERROR: no rows survived the merge -- check that --predictions was generated from --val-smiles.",
              file=sys.stderr)
        sys.exit(1)

    rows = []
    skipped = []
    for task in target_cols:
        true_col = task if task in merged.columns and task not in preds.columns else f"{task}_true"
        pred_col = task if task in preds.columns and f"{task}_pred" not in merged.columns else f"{task}_pred"
        if true_col not in merged.columns:
            true_col = task  # fallback: only present once, no suffix applied
        if pred_col not in merged.columns:
            # chemprop predict typically names prediction columns identically to
            # the target column when --drop-extra-columns is used and there's no
            # collision; handle both cases defensively.
            candidate = [c for c in preds.columns if c == task]
            if candidate:
                pred_col = candidate[0]
            else:
                skipped.append((task, "prediction column not found"))
                continue

        y_true_raw = pd.to_numeric(merged[true_col], errors="coerce")
        y_pred_raw = pd.to_numeric(merged[pred_col], errors="coerce")
        mask = y_true_raw.notna() & y_pred_raw.notna()
        y_true = y_true_raw[mask].to_numpy()
        y_pred = y_pred_raw[mask].to_numpy()

        if len(y_true) < 2 or len(np.unique(y_true)) < 2:
            skipped.append((task, f"degenerate val split (n={len(y_true)}, classes={len(np.unique(y_true)) if len(y_true) else 0})"))
            continue

        try:
            pr_auc = average_precision_score(y_true, y_pred)
        except ValueError:
            pr_auc = np.nan
        try:
            auroc = roc_auc_score(y_true, y_pred)
        except ValueError:
            auroc = np.nan
        y_pred_bin = (y_pred >= 0.5).astype(int)
        try:
            mcc = matthews_corrcoef(y_true, y_pred_bin)
        except ValueError:
            mcc = np.nan
        try:
            f1 = f1_score(y_true, y_pred_bin, zero_division=0)
        except ValueError:
            f1 = np.nan

        rows.append({"target": task, "n_val": len(y_true), "pr_auc": pr_auc, "auroc": auroc, "mcc": mcc, "f1": f1})

    report_df = pd.DataFrame(rows)
    n_scored = len(report_df)
    n_skipped = len(skipped)

    with open(args.output, "w") as f:
        f.write(f"=== Validation-set metrics for strategy: {args.strategy_name} ===\n")
        f.write(f"Tasks scored: {n_scored} / {len(target_cols)} (skipped: {n_skipped})\n\n")
        if n_scored > 0:
            f.write("MACRO-AVERAGE (mean across scored tasks -- this is the number to compare across strategies):\n")
            f.write(f"  PR-AUC (primary): {report_df['pr_auc'].mean():.4f}\n")
            f.write(f"  AUROC:            {report_df['auroc'].mean():.4f}\n")
            f.write(f"  MCC:              {report_df['mcc'].mean():.4f}\n")
            f.write(f"  F1:               {report_df['f1'].mean():.4f}\n\n")
            f.write(f"  Median PR-AUC:    {report_df['pr_auc'].median():.4f}\n\n")
        else:
            f.write("No tasks had a usable validation split (all degenerate) -- cannot score this strategy.\n\n")
        f.write(f"Skipped tasks ({n_skipped}):\n")
        for task, reason in skipped[:50]:
            f.write(f"  {task}: {reason}\n")
        if n_skipped > 50:
            f.write(f"  ... and {n_skipped - 50} more\n")

    if n_scored > 0:
        report_df.to_csv(args.output.replace(".txt", "_per_task.csv"), index=False)

    print(f"Wrote {args.output}")
    if n_scored > 0:
        print(f"Macro PR-AUC: {report_df['pr_auc'].mean():.4f}  |  Macro AUROC: {report_df['auroc'].mean():.4f}  |  "
              f"Macro MCC: {report_df['mcc'].mean():.4f}  |  Macro F1: {report_df['f1'].mean():.4f}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# ============================================================
# KDM1A 132-PROTEIN IMBALANCE COMPARISON -- STEP 2
# Run all 10 strategies back-to-back, ONE Python process, using chemprop's
# Python API directly (not the CLI) so every strategy shares identical data
# loading / featurization / CheMeleon init / split code -- the CLI would
# force 10 separate subprocess calls with more room for silent drift between
# runs (e.g. a flag typo that only breaks one strategy).
#
# Each strategy is wrapped in try/except: a failure is logged to
# run_manifest.csv and the loop moves on, per your explicit instruction not
# to let one crash kill the whole comparison.
#
# WHAT NEVER HAPPENS HERE: nothing in this script reads
# kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv. Only step4 does, once, at the
# very end, after a winner is picked from THIS step's val-set results.
#
# HONESTY NOTE ON THE PYTHON API -- READ THIS BEFORE RUNNING
# -------------------------------------------------------------
# I do not have a way to execute chemprop myself in this environment, so the
# exact call signatures below (MoleculeDatapoint.from_smi, build_dataloader,
# BondMessagePassing hparams, MPNN constructor args, BinaryClassificationFFN
# args) are reconstructed from chemprop v2's documented public API and the
# tutorial pattern referenced in your project's own sockeye script comments
# -- NOT verified by running them here. The CLI-based single-strategy path
# in your existing sockeye_train_chemeleon.slurm IS fully verified (you've
# run it successfully). Given that, run this script's --smoke-test mode
# FIRST on a login node or short interactive GPU session (small data subset,
# 2 epochs) before submitting the full 10-strategy SLURM job. If any API
# call errors, the error message will point at exactly which chemprop call
# needs a signature fix -- check `chemprop --version` and that function's
# current signature with `help()` / `inspect.signature()` in your env and
# patch here; the strategy logic (which loss, which data, which weights)
# does not depend on getting the exact call signature right on the first try.
# ============================================================

import argparse
import csv
import json
import time
import traceback
from pathlib import Path

import numpy as np
import torch

_default_ckpt = Path.home() / ".chemprop" / "chemeleon_mp.pt"
CHEMELEON_CKPT = str(_default_ckpt) if _default_ckpt.exists() else None
# Auto-resolves to ~/.chemprop/chemeleon_mp.pt at runtime (matches where your working
# sockeye_train_chemeleon.slurm / sockeye_00_setup_env.sh already places it) -- no per-machine
# hand-edit needed. Falls back to None (which main() checks and fails loudly on) only if that
# file genuinely isn't there, so a missing checkpoint still can't silently slip through.
OUT_DIR = Path("strategy_runs")
TRAINVAL_CSV = "kdm1a132_trainval.csv"
TRAINVAL_SPLITS = "kdm1a132_trainval_splits.json"
OVERSAMPLED_CSV = "kdm1a132_trainval_oversampled5x.csv"
OVERSAMPLED_SPLITS = "kdm1a132_trainval_oversampled5x_splits.json"
TASK_STATS_CSV = "kdm1a132_train_task_stats.csv"

MAX_EPOCHS = 50
PATIENCE = 5
BATCH_SIZE = 64
ENSEMBLE_N = 5
NUM_WORKERS = 4

STRATEGIES = [
    "1_baseline",
    "2_mcc_loss",
    "3_oversample_baseline",
    "4_oversample_mcc",
    "5_task_reweight",
    "6_per_task_pos_weight",
    "7_focal_loss",
    "8_ensemble_baseline",
    "9_oversample_task_reweight",
    "10_task_reweight_mcc",
]


def load_task_cols(csv_path):
    with open(csv_path) as f:
        header = next(csv.reader(f))
    return header[1:]


def load_task_stats(stats_csv):
    """Returns dict task -> (n_pos, n_neg, pos_weight, task_weight), TRAIN-only."""
    out = {}
    with open(stats_csv) as f:
        for row in csv.DictReader(f):
            out[row["task"]] = dict(
                n_pos=int(row["n_pos_train"]),
                n_neg=int(row["n_neg_train"]),
                pos_weight=float(row["pos_weight"]) if row["pos_weight"] else None,
                task_weight=float(row["task_weight_inv_freq"]),
            )
    return out


def load_rows_and_ys(csv_path, task_cols):
    smis, ys = [], []
    with open(csv_path) as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            smis.append(row[0])
            ys.append([float(v) if v != "" else np.nan for v in row[1:]])
    return smis, np.array(ys, dtype=np.float32)


def build_chemeleon_mp():
    """Load CheMeleon's pretrained BondMessagePassing weights via the Python API
    (mirrors --from-foundation CHEMELEON's underlying mechanism, per this
    project's own established note in sockeye_train_chemeleon.slurm)."""
    from chemprop import nn as cp_nn

    ckpt = torch.load(CHEMELEON_CKPT, map_location="cpu", weights_only=False)
    hparams = ckpt.get("hyper_parameters", ckpt.get("hparams"))
    state_dict = ckpt.get("state_dict", ckpt)
    mp = cp_nn.BondMessagePassing(**hparams)
    # state_dict keys may be prefixed (e.g. "message_passing.") depending on how
    # CheMeleon's checkpoint was saved -- strip a common prefix if load fails raw.
    try:
        mp.load_state_dict(state_dict)
    except RuntimeError:
        stripped = {k.split(".", 1)[1]: v for k, v in state_dict.items() if "." in k}
        mp.load_state_dict(stripped)
    return mp


def build_datasets(smis, ys, split_idx, featurizer_cls):
    from chemprop import data as cp_data

    datapoints = [cp_data.MoleculeDatapoint.from_smi(s, y) for s, y in zip(smis, ys)]
    train_dp = [datapoints[i] for i in split_idx["train"]]
    val_dp = [datapoints[i] for i in split_idx["val"]]
    featurizer = featurizer_cls()
    train_dset = cp_data.MoleculeDataset(train_dp, featurizer)
    val_dset = cp_data.MoleculeDataset(val_dp, featurizer)
    return train_dset, val_dset


def build_model(n_tasks, criterion, mp):
    from chemprop import nn as cp_nn
    from chemprop import models as cp_models
    from chemprop.nn.metrics import BCELoss

    agg = cp_nn.MeanAggregation()
    # CheMeleon's message-passing output is 2048-dim (confirmed empirically on Sockeye --
    # RuntimeError: mat1 and mat2 shapes cannot be multiplied (45x2048 and 300x300) -- the FFN
    # was defaulting to chemprop's standard 300-dim input instead of matching CheMeleon's much
    # larger pretrained network, since input_dim isn't auto-inferred from mp via the Python API
    # the way the CLI wires it up internally). Read mp's real output size directly so this stays
    # correct even if a differently-sized foundation checkpoint is swapped in later.
    input_dim = getattr(mp, "output_dim", 2048)
    ffn = cp_nn.BinaryClassificationFFN(n_tasks=n_tasks, input_dim=input_dim, criterion=criterion)
    # metrics=[] did NOT avoid the crash (chemprop treats an empty list as falsy and silently
    # substitutes crash-prone AUROC/accuracy defaults). metrics=[criterion] fixed that for
    # BCE-based strategies, but broke on Sockeye for BinaryMCCLoss specifically: MCC internally
    # accumulates TP/FP/TN/FN counts (confirmed via "ValueError: No samples to concatenate" in
    # chemprop's own metrics.py) -- the exact same zero-count crash family as AUROC/accuracy,
    # just reached through MCC's own accounting instead of torchmetrics'. Fix: always use a
    # FRESH, plain BCELoss() as the live "metric" regardless of which loss `criterion` actually
    # is -- metrics here are purely for logging, decoupled from what's used for backprop, so this
    # is safe for every strategy (BCE, MCC, focal, per-task-weighted alike) since plain BCE's
    # masked-average mechanism is the one thing confirmed not to crash across every run so far.
    return cp_models.MPNN(mp, agg, ffn, batch_norm=True, metrics=[BCELoss()])


def get_criterion(strategy, task_cols, task_stats, task_weights_tensor):
    from chemprop.nn.metrics import BCELoss, BinaryMCCLoss
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from kdm1a132_custom_losses import FocalBCELoss, PerTaskPosWeightBCELoss

    if strategy in ("1_baseline", "3_oversample_baseline", "8_ensemble_baseline"):
        return BCELoss()
    if strategy in ("2_mcc_loss", "4_oversample_mcc"):
        return BinaryMCCLoss()
    if strategy == "5_task_reweight":
        return BCELoss(task_weights=task_weights_tensor)
    if strategy == "6_per_task_pos_weight":
        pw = [task_stats[t]["pos_weight"] or 1.0 for t in task_cols]
        return PerTaskPosWeightBCELoss(pos_weight_per_task=pw)
    if strategy == "7_focal_loss":
        return FocalBCELoss(gamma=2.0, alpha=0.5)
    if strategy == "9_oversample_task_reweight":
        return BCELoss(task_weights=task_weights_tensor)
    if strategy == "10_task_reweight_mcc":
        return BinaryMCCLoss(task_weights=task_weights_tensor)
    raise ValueError(f"Unhandled strategy {strategy}")


def data_for_strategy(strategy, base_smis, base_ys, base_split, os_smis, os_ys, os_split):
    if strategy.startswith(("3_", "4_", "9_")):
        return os_smis, os_ys, os_split
    return base_smis, base_ys, base_split


def train_one_model(strategy, mpnn, train_dset, val_dset, seed, out_dir):
    from chemprop import data as cp_data
    from lightning import pytorch as pl

    pl.seed_everything(seed)
    train_loader = cp_data.build_dataloader(
        train_dset, batch_size=BATCH_SIZE, num_workers=NUM_WORKERS, shuffle=True
    )
    val_loader = cp_data.build_dataloader(
        val_dset, batch_size=BATCH_SIZE, num_workers=NUM_WORKERS, shuffle=False
    )
    early_stop = pl.callbacks.EarlyStopping(monitor="val_loss", patience=PATIENCE, mode="min")
    trainer = pl.Trainer(
        max_epochs=MAX_EPOCHS,
        accelerator="gpu" if torch.cuda.is_available() else "cpu",
        devices=1,
        callbacks=[early_stop],
        default_root_dir=str(out_dir),
        enable_progress_bar=False,
    )
    trainer.fit(mpnn, train_loader, val_loader)
    val_preds = torch.cat(trainer.predict(mpnn, val_loader), dim=0).cpu().numpy()
    return val_preds


def run_strategy(strategy, task_cols, task_stats, task_weights_tensor,
                  base_smis, base_ys, base_split, os_smis, os_ys, os_split, out_dir):
    from chemprop import featurizers as cp_feat

    smis, ys, split_idx = data_for_strategy(
        strategy, base_smis, base_ys, base_split, os_smis, os_ys, os_split
    )
    train_dset, val_dset = build_datasets(
        smis, ys, split_idx, cp_feat.SimpleMoleculeMolGraphFeaturizer
    )
    criterion = get_criterion(strategy, task_cols, task_stats, task_weights_tensor)

    n_models = ENSEMBLE_N if strategy == "8_ensemble_baseline" else 1
    all_val_preds = []
    for m in range(n_models):
        mp = build_chemeleon_mp()
        mpnn = build_model(len(task_cols), criterion, mp)
        preds = train_one_model(strategy, mpnn, train_dset, val_dset, seed=100 + m, out_dir=out_dir)
        all_val_preds.append(preds)
    val_preds = np.mean(all_val_preds, axis=0)

    # Save predictions + true labels for val set for step3 to score.
    val_targets = ys[split_idx["val"]]
    np.savez(
        out_dir / f"{strategy}_val_predictions.npz",
        preds=val_preds, targets=val_targets, task_cols=np.array(task_cols),
    )
    return {"n_val_rows": len(split_idx["val"]), "n_models": n_models}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke-test", action="store_true")
    ap.add_argument("--only", nargs="*", default=None,
                     help="Run only these strategy names (for debugging one at a time).")
    args = ap.parse_args()

    if CHEMELEON_CKPT is None:
        raise RuntimeError("CHEMELEON_CKPT auto-resolved to None -- ~/.chemprop/chemeleon_mp.pt "
                            "doesn't exist on this machine. Run sockeye_00_setup_env.sh (or "
                            "otherwise place the CheMeleon checkpoint at that path) before running.")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    task_cols = load_task_cols(TRAINVAL_CSV)
    task_stats = load_task_stats(TASK_STATS_CSV)
    task_weights_tensor = torch.tensor([task_stats[t]["task_weight"] for t in task_cols],
                                        dtype=torch.float32)

    base_smis, base_ys = load_rows_and_ys(TRAINVAL_CSV, task_cols)
    with open(TRAINVAL_SPLITS) as f:
        base_split = json.load(f)[0]

    os_task_cols = load_task_cols(OVERSAMPLED_CSV)
    assert os_task_cols == task_cols, "Task column order mismatch between base and oversampled CSVs!"
    os_smis, os_ys = load_rows_and_ys(OVERSAMPLED_CSV, task_cols)
    with open(OVERSAMPLED_SPLITS) as f:
        os_split = json.load(f)[0]

    if args.smoke_test:
        global MAX_EPOCHS, PATIENCE, ENSEMBLE_N
        MAX_EPOCHS, PATIENCE, ENSEMBLE_N = 2, 1, 2
        task_cols = task_cols[:5]
        base_ys, os_ys = base_ys[:, :5], os_ys[:, :5]
        print("SMOKE TEST: 2 epochs, patience=1, ensemble=2, first 5 tasks only.")

    strategies_to_run = args.only if args.only else STRATEGIES
    manifest_path = OUT_DIR / "run_manifest.csv"

    # Preserve prior results for strategies NOT being rerun this time (e.g. `--only` reruns just
    # the strategies that previously failed) -- confirmed this matters: without it, a targeted
    # rerun would silently overwrite run_manifest.csv and lose the record of strategies that
    # already succeeded, even though their .npz predictions are still sitting on disk untouched.
    prior_rows = {}
    if manifest_path.exists():
        with open(manifest_path) as f:
            for row in csv.DictReader(f):
                prior_rows[row["strategy"]] = row
        print(f"Found existing {manifest_path} with {len(prior_rows)} prior result(s) -- "
              f"merging (only {strategies_to_run} will be re-run/overwritten).")

    new_rows = {}
    for strategy in strategies_to_run:
        print(f"\n{'='*60}\nSTRATEGY: {strategy}\n{'='*60}")
        t0 = time.time()
        try:
            result = run_strategy(
                strategy, task_cols, task_stats, task_weights_tensor,
                base_smis, base_ys, base_split, os_smis, os_ys, os_split, OUT_DIR,
            )
            elapsed = time.time() - t0
            new_rows[strategy] = dict(strategy=strategy, status="OK", elapsed_sec=f"{elapsed:.1f}",
                                       n_val_rows=result["n_val_rows"], n_models=result["n_models"], error="")
            print(f"{strategy} OK in {elapsed:.1f}s")
        except Exception as e:
            elapsed = time.time() - t0
            err = f"{type(e).__name__}: {e}"
            new_rows[strategy] = dict(strategy=strategy, status="FAILED", elapsed_sec=f"{elapsed:.1f}",
                                       n_val_rows="", n_models="", error=err)
            print(f"{strategy} FAILED after {elapsed:.1f}s: {err}")
            traceback.print_exc()

    merged = {**prior_rows, **new_rows}  # new results win for any strategy that was rerun
    with open(manifest_path, "w", newline="") as mf:
        writer = csv.DictWriter(mf, fieldnames=["strategy", "status", "elapsed_sec",
                                                 "n_val_rows", "n_models", "error"])
        writer.writeheader()
        for strategy in STRATEGIES:  # write in canonical order, not dict/insertion order
            if strategy in merged:
                writer.writerow(merged[strategy])

    print(f"\nAll requested strategies attempted. {manifest_path} now has "
          f"{len(merged)}/{len(STRATEGIES)} total strategy results (prior + this run merged). "
          f"See {OUT_DIR}/<strategy>_val_predictions.npz for each successful strategy's "
          f"val-set predictions (input to step3).")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# ============================================================
# KDM1A 132-PROTEIN IMBALANCE COMPARISON -- STEP 4 (run ONCE)
# Retrain the winning strategy (frozen: strategy + hyperparameters +
# per-task thresholds from strategy_runs/WINNER.json) at full budget, then
# evaluate on kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv EXACTLY ONCE.
#
# This is the ONLY script in the whole pipeline that reads the reserved test
# file. Steps 1-3 never touch it. Do not run this more than once per project
# decision -- if you do, you are no longer doing a single confirmatory test
# evaluation, you're using the test set for model selection, which defeats
# the entire point of locking it.
#
# Writes: strategy_runs/FINAL_TEST_RESULTS.json  -- the one number(s) you report.
# ============================================================

import json
import sys
from pathlib import Path

import numpy as np
import torch
from sklearn.metrics import average_precision_score, roc_auc_score, matthews_corrcoef, f1_score

sys.path.insert(0, str(Path(__file__).parent))
from kdm1a132_step2_run_all_strategies import (  # reuse the exact same data/model code
    CHEMELEON_CKPT, TASK_STATS_CSV, TRAINVAL_CSV, TRAINVAL_SPLITS,
    OVERSAMPLED_CSV, OVERSAMPLED_SPLITS, MAX_EPOCHS, PATIENCE, BATCH_SIZE, NUM_WORKERS,
    load_task_cols, load_task_stats, load_rows_and_ys, build_chemeleon_mp,
    build_datasets, build_model, get_criterion, data_for_strategy,
)

OUT_DIR = Path("strategy_runs")
TEST_CSV = "kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv"


def main():
    if CHEMELEON_CKPT is None:
        raise RuntimeError("CHEMELEON_CKPT auto-resolved to None -- ~/.chemprop/chemeleon_mp.pt "
                            "doesn't exist on this machine. Run sockeye_00_setup_env.sh (or "
                            "otherwise place the CheMeleon checkpoint at that path) before "
                            "running step4. (step4 reuses step2's build_chemeleon_mp(), which "
                            "reads that same global -- if it's still None you'd otherwise get a "
                            "confusing torch.load(None) error deep into a long training run.)")
    winner_path = OUT_DIR / "WINNER.json"
    if not winner_path.exists():
        raise FileNotFoundError(f"{winner_path} not found -- run step3 first to pick a winner.")
    with open(winner_path) as f:
        winner = json.load(f)
    strategy = winner["winning_strategy"]
    frozen_thresholds = winner["frozen_thresholds_per_task"]
    print(f"Retraining winning strategy: {strategy}")
    # real_tier_pr_auc is the selection metric (real data only); fall back to the old
    # macro_pr_auc key for compatibility with WINNER.json files from before two-tier
    # scoring existed (the old real-only-split run).
    if "real_tier_pr_auc" in winner:
        print(f"(selected on REAL-TIER val macro PR-AUC = {winner['real_tier_pr_auc']:.4f}, "
              f"{winner.get('n_tasks_real_tier', '?')} real-data tasks, in step3)")
    else:
        print(f"(selected on val macro PR-AUC = {winner['macro_pr_auc']:.4f} in step3)")

    confirm = input(
        f"\nThis will evaluate on the RESERVED TEST SET exactly once, using strategy "
        f"'{strategy}'. Type the strategy name again to confirm: "
    )
    if confirm.strip() != strategy:
        print("Confirmation did not match -- aborting. Nothing was run.")
        return

    task_cols = load_task_cols(TRAINVAL_CSV)
    task_stats = load_task_stats(TASK_STATS_CSV)
    task_weights_tensor = torch.tensor([task_stats[t]["task_weight"] for t in task_cols],
                                        dtype=torch.float32)

    base_smis, base_ys = load_rows_and_ys(TRAINVAL_CSV, task_cols)
    with open(TRAINVAL_SPLITS) as f:
        base_split = json.load(f)[0]
    os_smis, os_ys = load_rows_and_ys(OVERSAMPLED_CSV, task_cols)
    with open(OVERSAMPLED_SPLITS) as f:
        os_split = json.load(f)[0]

    from chemprop import featurizers as cp_feat, data as cp_data
    from lightning import pytorch as pl

    smis, ys, split_idx = data_for_strategy(
        strategy, base_smis, base_ys, base_split, os_smis, os_ys, os_split
    )
    train_dset, val_dset = build_datasets(
        smis, ys, split_idx, cp_feat.SimpleMoleculeMolGraphFeaturizer
    )
    criterion = get_criterion(strategy, task_cols, task_stats, task_weights_tensor)

    mp = build_chemeleon_mp()
    mpnn = build_model(len(task_cols), criterion, mp)

    pl.seed_everything(2026)  # final run -- fixed seed, distinct from step2's exploratory seeds
    train_loader = cp_data.build_dataloader(train_dset, batch_size=BATCH_SIZE,
                                             num_workers=NUM_WORKERS, shuffle=True)
    val_loader = cp_data.build_dataloader(val_dset, batch_size=BATCH_SIZE,
                                           num_workers=NUM_WORKERS, shuffle=False)
    early_stop = pl.callbacks.EarlyStopping(monitor="val_loss", patience=PATIENCE, mode="min")
    trainer = pl.Trainer(
        max_epochs=MAX_EPOCHS,
        accelerator="gpu" if torch.cuda.is_available() else "cpu",
        devices=1,
        callbacks=[early_stop],
        default_root_dir=str(OUT_DIR / "final_model"),
        enable_progress_bar=False,
    )
    trainer.fit(mpnn, train_loader, val_loader)

    # ---- Build test dataset (SMILES + labels, never seen until this exact line) ----
    test_smis, test_ys = load_rows_and_ys(TEST_CSV, task_cols)
    test_dp = [cp_data.MoleculeDatapoint.from_smi(s, y) for s, y in zip(test_smis, test_ys)]
    test_dset = cp_data.MoleculeDataset(test_dp, cp_feat.SimpleMoleculeMolGraphFeaturizer())
    test_loader = cp_data.build_dataloader(test_dset, batch_size=BATCH_SIZE,
                                            num_workers=NUM_WORKERS, shuffle=False)

    test_preds = torch.cat(trainer.predict(mpnn, test_loader), dim=0).cpu().numpy()

    # ---- Score test set using thresholds FROZEN in step3 (val-derived, never test-derived) ----
    results = {}
    pr_aucs, aurocs, mccs, f1s = [], [], [], []
    for t, task in enumerate(task_cols):
        y_true_full = test_ys[:, t]
        valid = ~np.isnan(y_true_full)
        y_true = y_true_full[valid].astype(int)
        y_prob = test_preds[valid, t]
        if len(np.unique(y_true)) < 2:
            results[task] = {"skipped": True, "reason": "single class in test split"}
            continue
        thr = frozen_thresholds.get(task, 0.5)
        y_pred = (y_prob >= thr).astype(int)
        pr_auc = average_precision_score(y_true, y_prob)
        auroc = roc_auc_score(y_true, y_prob)
        mcc = matthews_corrcoef(y_true, y_pred) if len(np.unique(y_pred)) > 1 else 0.0
        f1 = f1_score(y_true, y_pred, zero_division=0)
        # float(...)/int(...) here: sklearn returns numpy scalars, which json.dump can't
        # serialize natively -- confirmed on Sockeye this exact class of bug killed step3's
        # WINNER.json write ("Object of type float32 is not JSON serializable"). Casting
        # everything to native Python types before it goes into `final`/`results` avoids the
        # same crash happening here, in the one script we can't afford to have fail silently.
        results[task] = dict(pr_auc=float(pr_auc), auroc=float(auroc), mcc=float(mcc), f1=float(f1),
                              threshold_used=float(thr), n_test=int(valid.sum()))
        pr_aucs.append(pr_auc); aurocs.append(auroc); mccs.append(mcc); f1s.append(f1)

    final = dict(
        strategy=strategy,
        macro_test_pr_auc=float(np.mean(pr_aucs)),
        macro_test_auroc=float(np.mean(aurocs)),
        macro_test_mcc=float(np.mean(mccs)),
        macro_test_f1=float(np.mean(f1s)),
        n_tasks_scored=len(pr_aucs),
        n_tasks_skipped=len(task_cols) - len(pr_aucs),
        per_task=results,
        note="THIS IS THE ONLY TEST-SET EVALUATION IN THE WHOLE PROJECT. "
             "Report macro_test_pr_auc as the headline number.",
    )
    out_path = OUT_DIR / "FINAL_TEST_RESULTS.json"
    with open(out_path, "w") as f:
        json.dump(final, f, indent=2)
    print(f"\n{'='*60}\nFINAL TEST RESULTS (strategy={strategy})\n"
          f"  macro PR-AUC = {final['macro_test_pr_auc']:.4f}\n"
          f"  macro AUROC  = {final['macro_test_auroc']:.4f}\n"
          f"  macro MCC    = {final['macro_test_mcc']:.4f}\n"
          f"  macro F1     = {final['macro_test_f1']:.4f}\n"
          f"  ({final['n_tasks_scored']} tasks scored, {final['n_tasks_skipped']} skipped)\n"
          f"Wrote {out_path}\n{'='*60}")


if __name__ == "__main__":
    main()

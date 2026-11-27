#!/usr/bin/env python3
# ============================================================
# KDM1A 132-PROTEIN IMBALANCE COMPARISON -- STEP 3
# Score every strategy's VAL-set predictions (never test), pick the winner
# by macro-averaged PR-AUC, freeze a classification threshold from val
# predictions only, and write the selection report.
#
# Reads: strategy_runs/<strategy>_val_predictions.npz  (from step2)
# Writes: strategy_runs/per_task_metrics.csv   -- every task x every strategy
#         strategy_runs/strategy_summary.csv   -- one row per strategy, macro-avg metrics
#         strategy_runs/WINNER.json            -- the selected strategy + frozen threshold
#
# METRIC RULES (per your spec):
#   - Never accuracy for selection.
#   - Primary/selection metric: PR-AUC (average precision), per task, macro-averaged.
#   - AUROC, MCC, F1 reported for context only, not for selection.
#   - Any task whose VAL split has only one class is skipped for that task's
#     row (not counted in the macro average, logged as skipped).
#   - MCC/F1 need a threshold -- frozen by maximizing F1 on VAL predictions
#     only (standard threshold-freezing practice; never touches test).
#
# ENRICHMENT METRICS (EF, BEDROC) -- added after discovering 103/132 proteins
# get skipped above for having only one class in their VAL split:
#   - EF (Enrichment Factor) and BEDROC come from virtual-screening literature --
#     they ask "how close to the top of a ranked list do the true binders end up,"
#     rather than "how well are the two classes separated." Computed here via
#     RDKit's rdkit.ML.Scoring.Scoring (real library code, not a hand reimplementation
#     of the BEDROC math -- RDKit is already a chemprop dependency, so no new install).
#   - HONESTY NOTE: computed against the SAME val-set rows as everything else above,
#     these still require >=1 binder AND >=1 non-binder present in that task's val
#     rows to be defined -- exactly the same requirement PR-AUC has.
#   - alpha=20.0 is RDKit's own standard default for BEDROC (moderate early-recognition
#     weighting); EF reported at the top 5%, 10%, and 20% of each task's ranked val set.
#
# TWO-TIER REPORTING (added for the scaffold-stratified + decoy-augmented rerun) --
#   The 132 proteins now split into two tiers, read from kdm1a132_protein_tier.csv
#   (built once in step0c from the REAL, pre-decoy matrix):
#     "real"            -- 65 proteins with a real binder AND a real non-binder
#                           somewhere in the actual lab data. These metrics are
#                           directly comparable to genuine assay-based performance.
#     "decoy_augmented" -- 67 proteins that only have real binders; their
#                           non-binder examples (train/val/test alike) are
#                           synthetic property-matched decoys, NOT real
#                           measurements (see step0b). Metrics for this tier
#                           measure something related but NOT equivalent --
#                           "can the model tell a real binder from a
#                           plausible-looking decoy," not "can it tell a real
#                           binder from a real non-binder." Never averaged
#                           together with the real tier, and never used alone
#                           to declare a strategy the overall winner.
#   If kdm1a132_protein_tier.csv is missing (e.g. scoring the OLD real-only run),
#   every task falls back to tier "real" and only one number is reported --
#   behaves exactly like the pre-tiering version of this script.
# ============================================================

import csv
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score, matthews_corrcoef, f1_score

try:
    from rdkit.ML.Scoring.Scoring import CalcBEDROC, CalcEnrichment
    _HAVE_RDKIT_SCORING = True
except ImportError:
    _HAVE_RDKIT_SCORING = False
    print("WARNING: rdkit.ML.Scoring.Scoring not importable -- EF/BEDROC columns will be NaN. "
          "chemprop depends on rdkit so this should normally be present; check the env if you see this.")

EF_FRACTIONS = [0.05, 0.10, 0.20]
BEDROC_ALPHA = 20.0

OUT_DIR = Path("strategy_runs")
TIER_FILE = Path("kdm1a132_protein_tier.csv")


def load_tiers():
    """protein -> 'real' | 'decoy_augmented'. Falls back to 'real' for every task
    if the tier file isn't present (old real-only-split runs)."""
    if not TIER_FILE.exists():
        print(f"NOTE: {TIER_FILE} not found -- treating all tasks as tier 'real' "
              f"(single-tier reporting, same behavior as before two-tier support was added).")
        return {}
    with open(TIER_FILE) as f:
        return {r["protein"]: r["tier"] for r in csv.DictReader(f)}


def enrichment_metrics(y_true, y_prob):
    """EF@5%/10%/20% and BEDROC(alpha=20), via RDKit's real implementations.
    Requires both classes present (same requirement as PR-AUC) -- caller already
    guarantees this before calling. Returns dict with keys ef5/ef10/ef20/bedroc,
    all NaN if rdkit.ML.Scoring.Scoring isn't importable."""
    if not _HAVE_RDKIT_SCORING:
        return dict(ef5=np.nan, ef10=np.nan, ef20=np.nan, bedroc=np.nan)
    order = np.argsort(-y_prob)  # descending by predicted probability
    scores = [[float(y_prob[i]), int(y_true[i])] for i in order]
    try:
        ef5, ef10, ef20 = CalcEnrichment(scores, 1, EF_FRACTIONS)
        bedroc = CalcBEDROC(scores, 1, BEDROC_ALPHA)
    except Exception as e:
        print(f"  WARNING: EF/BEDROC calc failed ({type(e).__name__}: {e}) -- reporting NaN for this task.")
        return dict(ef5=np.nan, ef10=np.nan, ef20=np.nan, bedroc=np.nan)
    return dict(ef5=ef5, ef10=ef10, ef20=ef20, bedroc=bedroc)


def best_f1_threshold(y_true, y_prob):
    """Sweep thresholds on VAL predictions only, return the one maximizing F1."""
    thresholds = np.unique(np.clip(y_prob, 1e-6, 1 - 1e-6))
    if len(thresholds) > 200:
        thresholds = np.quantile(thresholds, np.linspace(0, 1, 200))
    best_t, best_f1 = 0.5, -1.0
    for t in thresholds:
        pred = (y_prob >= t).astype(int)
        if pred.sum() == 0 or pred.sum() == len(pred):
            continue
        f1 = f1_score(y_true, pred, zero_division=0)
        if f1 > best_f1:
            best_f1, best_t = f1, t
    return best_t, best_f1


def score_strategy(npz_path):
    d = np.load(npz_path, allow_pickle=True)
    preds, targets, task_cols = d["preds"], d["targets"], d["task_cols"]
    n_tasks = preds.shape[1]

    rows = []
    for t in range(n_tasks):
        y_true_full = targets[:, t]
        valid = ~np.isnan(y_true_full)
        y_true = y_true_full[valid].astype(int)
        y_prob = preds[valid, t]

        if len(np.unique(y_true)) < 2:
            rows.append(dict(task=task_cols[t], skipped=True, n_val=int(valid.sum()),
                              pr_auc=np.nan, auroc=np.nan, mcc=np.nan, f1=np.nan, threshold=np.nan,
                              ef5=np.nan, ef10=np.nan, ef20=np.nan, bedroc=np.nan))
            continue

        pr_auc = average_precision_score(y_true, y_prob)
        auroc = roc_auc_score(y_true, y_prob)
        thr, _ = best_f1_threshold(y_true, y_prob)
        y_pred = (y_prob >= thr).astype(int)
        mcc = matthews_corrcoef(y_true, y_pred) if len(np.unique(y_pred)) > 1 else 0.0
        f1 = f1_score(y_true, y_pred, zero_division=0)
        enrich = enrichment_metrics(y_true, y_prob)

        rows.append(dict(task=task_cols[t], skipped=False, n_val=int(valid.sum()),
                          pr_auc=pr_auc, auroc=auroc, mcc=mcc, f1=f1, threshold=thr, **enrich))
    return rows


def macro(scored, key):
    vals = [r[key] for r in scored]
    return float(np.nanmean(vals)) if vals else float("nan")


def main():
    manifest_path = OUT_DIR / "run_manifest.csv"
    if not manifest_path.exists():
        raise FileNotFoundError(f"{manifest_path} not found -- run step2 first.")

    tiers = load_tiers()  # {} means "not available" -> everything treated as 'real'

    with open(manifest_path) as f:
        manifest = list(csv.DictReader(f))
    ok_strategies = [r["strategy"] for r in manifest if r["status"] == "OK"]
    print(f"Strategies that completed successfully in step2: {ok_strategies}")

    all_rows = []
    summary = []
    for strategy in ok_strategies:
        npz_path = OUT_DIR / f"{strategy}_val_predictions.npz"
        if not npz_path.exists():
            print(f"  WARNING: {strategy} marked OK in manifest but {npz_path} missing -- skipping.")
            continue
        rows = score_strategy(npz_path)
        for r in rows:
            r["strategy"] = strategy
            r["tier"] = tiers.get(r["task"], "real") if tiers else "real"
            all_rows.append(r)

        scored = [r for r in rows if not r["skipped"]]
        n_skipped = len(rows) - len(scored)
        real_scored = [r for r in scored if (tiers.get(r["task"], "real") if tiers else "real") == "real"]
        decoy_scored = [r for r in scored if tiers.get(r["task"]) == "decoy_augmented"]

        macro_pr_auc = macro(scored, "pr_auc")
        macro_auroc = macro(scored, "auroc")
        macro_mcc = macro(scored, "mcc")
        macro_f1 = macro(scored, "f1")
        macro_ef5 = macro(scored, "ef5")
        macro_ef10 = macro(scored, "ef10")
        macro_ef20 = macro(scored, "ef20")
        macro_bedroc = macro(scored, "bedroc")

        # real-tier-only metrics -- the number that's directly comparable to genuine
        # assay-based performance, and to every prior run of this project
        real_pr_auc = macro(real_scored, "pr_auc")
        real_auroc = macro(real_scored, "auroc")
        real_mcc = macro(real_scored, "mcc")
        real_f1 = macro(real_scored, "f1")

        # decoy-tier-only metrics -- "can it tell a real binder from a plausible decoy,"
        # kept fully separate, never blended into the real-tier number
        decoy_pr_auc = macro(decoy_scored, "pr_auc")
        decoy_auroc = macro(decoy_scored, "auroc")
        decoy_mcc = macro(decoy_scored, "mcc")
        decoy_f1 = macro(decoy_scored, "f1")

        summary.append(dict(strategy=strategy, n_tasks_scored=len(scored), n_tasks_skipped=n_skipped,
                             n_tasks_real_tier=len(real_scored), n_tasks_decoy_tier=len(decoy_scored),
                             macro_pr_auc=macro_pr_auc, macro_auroc=macro_auroc,
                             macro_mcc=macro_mcc, macro_f1=macro_f1,
                             macro_ef5=macro_ef5, macro_ef10=macro_ef10, macro_ef20=macro_ef20,
                             macro_bedroc=macro_bedroc,
                             real_tier_pr_auc=real_pr_auc, real_tier_auroc=real_auroc,
                             real_tier_mcc=real_mcc, real_tier_f1=real_f1,
                             decoy_tier_pr_auc=decoy_pr_auc, decoy_tier_auroc=decoy_auroc,
                             decoy_tier_mcc=decoy_mcc, decoy_tier_f1=decoy_f1))
        print(f"  {strategy}: ALL-TIER macro PR-AUC={macro_pr_auc:.4f} [{len(scored)} tasks scored, "
              f"{n_skipped} skipped]  |  REAL-TIER PR-AUC={real_pr_auc:.4f} [{len(real_scored)} tasks]  "
              f"|  DECOY-TIER PR-AUC={decoy_pr_auc:.4f} [{len(decoy_scored)} tasks]")

    # ---- write per-task detail ----
    per_task_path = OUT_DIR / "per_task_metrics.csv"
    with open(per_task_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["strategy", "task", "tier", "skipped", "n_val",
                                           "pr_auc", "auroc", "mcc", "f1", "threshold",
                                           "ef5", "ef10", "ef20", "bedroc"])
        w.writeheader()
        for r in all_rows:
            w.writerow(r)
    print(f"\nWrote {per_task_path} ({len(all_rows)} rows).")

    # ---- write strategy summary, sorted by REAL-TIER macro PR-AUC descending.
    # Selection is decided on REAL DATA ONLY (real_tier_pr_auc), never the decoy tier and
    # never the blended all-tier number -- synthetic decoy labels must not be able to sway
    # which strategy wins. EF/BEDROC and the decoy-tier numbers are reported for context only. ----
    summary.sort(key=lambda r: (r["real_tier_pr_auc"] if not np.isnan(r["real_tier_pr_auc"]) else -1), reverse=True)
    summary_path = OUT_DIR / "strategy_summary.csv"
    with open(summary_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["strategy", "n_tasks_scored", "n_tasks_skipped",
                                           "n_tasks_real_tier", "n_tasks_decoy_tier",
                                           "real_tier_pr_auc", "real_tier_auroc", "real_tier_mcc", "real_tier_f1",
                                           "decoy_tier_pr_auc", "decoy_tier_auroc", "decoy_tier_mcc", "decoy_tier_f1",
                                           "macro_pr_auc", "macro_auroc", "macro_mcc", "macro_f1",
                                           "macro_ef5", "macro_ef10", "macro_ef20", "macro_bedroc"])
        w.writeheader()
        for r in summary:
            w.writerow(r)
    print(f"Wrote {summary_path} (sorted by REAL-TIER macro PR-AUC -- the selection metric).")

    if not summary:
        raise RuntimeError("No strategy produced scoreable results -- nothing to select. "
                            "Check step2's run_manifest.csv for failures.")

    winner = summary[0]
    winner_strategy = winner["strategy"]
    winner_task_rows = [r for r in all_rows if r["strategy"] == winner_strategy and not r["skipped"]]
    # float(...) here: threshold/pr_auc/etc. come from numpy (np.float32/float64) via sklearn --
    # confirmed on Sockeye that json.dump chokes on those natively ("Object of type float32 is
    # not JSON serializable"). Casting to native Python float before writing fixes it.
    frozen_thresholds = {r["task"]: float(r["threshold"]) for r in winner_task_rows}

    winner_record = dict(
        winning_strategy=winner_strategy,
        selection_metric="macro-averaged PR-AUC on validation set, REAL DATA TIER ONLY "
                          "(decoy-augmented tier never used to pick the winner)",
        real_tier_pr_auc=float(winner["real_tier_pr_auc"]),
        real_tier_auroc=float(winner["real_tier_auroc"]),
        real_tier_mcc=float(winner["real_tier_mcc"]),
        real_tier_f1=float(winner["real_tier_f1"]),
        n_tasks_real_tier=int(winner["n_tasks_real_tier"]),
        decoy_tier_pr_auc=float(winner["decoy_tier_pr_auc"]) if not np.isnan(winner["decoy_tier_pr_auc"]) else None,
        decoy_tier_auroc=float(winner["decoy_tier_auroc"]) if not np.isnan(winner["decoy_tier_auroc"]) else None,
        decoy_tier_mcc=float(winner["decoy_tier_mcc"]) if not np.isnan(winner["decoy_tier_mcc"]) else None,
        decoy_tier_f1=float(winner["decoy_tier_f1"]) if not np.isnan(winner["decoy_tier_f1"]) else None,
        n_tasks_decoy_tier=int(winner["n_tasks_decoy_tier"]),
        decoy_tier_caveat="decoy_tier_* numbers measure whether the model can tell a real "
                          "binder from a synthetic property-matched decoy -- NOT a real "
                          "binder from a real non-binder. Not comparable number-for-number "
                          "to real_tier_* and never used for strategy selection.",
        macro_pr_auc=float(winner["macro_pr_auc"]),
        macro_auroc=float(winner["macro_auroc"]),
        macro_mcc=float(winner["macro_mcc"]),
        macro_f1=float(winner["macro_f1"]),
        macro_ef5=float(winner["macro_ef5"]) if not np.isnan(winner["macro_ef5"]) else None,
        macro_ef10=float(winner["macro_ef10"]) if not np.isnan(winner["macro_ef10"]) else None,
        macro_ef20=float(winner["macro_ef20"]) if not np.isnan(winner["macro_ef20"]) else None,
        macro_bedroc=float(winner["macro_bedroc"]) if not np.isnan(winner["macro_bedroc"]) else None,
        n_tasks_scored=int(winner["n_tasks_scored"]),
        n_tasks_skipped=int(winner["n_tasks_skipped"]),
        frozen_thresholds_per_task=frozen_thresholds,
        note="Thresholds frozen from VAL predictions only (best-F1 sweep). "
             "Test set has NOT been touched by anything in steps 1-3. "
             "Run step4 once, using this exact strategy config, to get the final "
             "reported test performance. EF/BEDROC cover the same tasks PR-AUC does "
             "(both need >=1 binder + >=1 non-binder in val) -- they do not cover the "
             "103 single/double-binder tasks; see project write-up Method E for that.",
    )
    winner_path = OUT_DIR / "WINNER.json"
    with open(winner_path, "w") as f:
        json.dump(winner_record, f, indent=2)
    print(f"\n{'='*60}\nWINNER: {winner_strategy}  "
          f"(REAL-TIER macro val PR-AUC = {winner['real_tier_pr_auc']:.4f}, "
          f"{winner['n_tasks_real_tier']} real-data tasks; "
          f"decoy-tier PR-AUC = {winner['decoy_tier_pr_auc']:.4f} for context, "
          f"{winner['n_tasks_decoy_tier']} decoy-augmented tasks)\n"
          f"Wrote {winner_path} -- this is what step4 reads.\n{'='*60}")


if __name__ == "__main__":
    main()

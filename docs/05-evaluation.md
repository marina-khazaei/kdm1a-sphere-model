# Stage 5 — Evaluation

How well the model actually performs, and what that number does and does not
mean. Every figure here was read from a file in the project record on
26 November 2026; the source is named in each case.

---

## The headline result

**SLURM job `kdm1a132_scafstrat_decoy_12580224`**, strategy
`8_ensemble_baseline`, scored once against the locked test set.
Source: `MODEL_PERFORMANCE_BASELINE_PINNED.md`, pinned 17 August 2026.

| Metric | Test |
|---|---|
| PR-AUC | **0.7597** |
| AUROC | 0.7265 |
| MCC | 0.4230 |
| F1 | 0.6213 |

**44 of 132 tasks were actually scored. 88 were skipped** because only one
class was present in the test split for those proteins.

That second line matters as much as the first. The headline PR-AUC describes
the third of the model that could be evaluated at all. For the remaining 88
proteins the test set contained only positives or only negatives, so no
discrimination metric is computable — a data-availability ceiling, not a
modelling failure.

### Validation versus test

| | PR-AUC | Tasks |
|---|---|---|
| Validation, real tier (used in step 3 to pick the strategy) | 0.8990 | 36 |
| Validation, macro across both tiers | 0.8935 | — |
| **Test, locked set, scored once** | **0.7597** | **44** |

The gap between 0.90 on validation and 0.76 on test is expected: validation was
used to select the strategy, so it carries selection optimism. The test number
is the honest one. Quote 0.7597, not 0.8990.

Strategy selection metrics are in `WINNER.json`; full test output including the
`per_task` breakdown is in `FINAL_TEST_RESULTS.json`, both under
`strategy_runs/` on Sockeye.

### Why PR-AUC and not just AUROC

With heavy class imbalance, AUROC is optimistic — it is insensitive to the
absolute number of false positives when negatives vastly outnumber positives.
PR-AUC is the more informative summary here.

But PR-AUC has a moving no-skill baseline: it equals the positive-class
prevalence, where AUROC's is always 0.5. **That baseline has not been computed
for this model**, so 0.7597 cannot yet be read as "this much better than
chance". `MODEL_PERFORMANCE_BASELINE_PINNED.md` records the three steps needed
to close this — pull the 44 scored tasks from `FINAL_TEST_RESULTS.json`,
confirm the matching test CSV, then compute per-task and pooled prevalence.
Until that is done, treat 0.7597 as a number to compare future retrains
against rather than an absolute statement of quality.

## For context: the outside-sphere model

A separate, larger model over a **1,164-protein** cytotoxicity / avoid-list
network. Job **12614967**, strategy `ensemble_baseline`.

| Tier | PR-AUC | Tasks |
|---|---|---|
| Real | 0.9029 | 398 |
| All | 0.9048 | 417 |
| Zero-negative | 0.9453 | 19 |

It also reports AUROC 0.8774, MCC 0.5736, F1 0.8294 on the real tier.

**The difference from the sphere model's 0.76 is structural, not a quality
gap.** 132 proteins in a narrow KDM1A neighbourhood is far sparser data than a
1,164-protein network, which is visible directly in the task counts: 398
scoreable tasks there against 44 here.

## Single-task baselines

Before the multi-task model there was a single-target KDM1A classifier using
classical machine learning on molecular descriptors.
Source: `kdm1a_model_metrics.csv`.

| Model | 5-fold scaffold-grouped CV (train) | Held-out scaffold test (20%) |
|---|---|---|
| | ROC-AUC · PR-AUC · BalAcc | ROC-AUC · PR-AUC · BalAcc |
| RandomForest | 0.9787 ± 0.0100 · 0.9956 ± 0.0023 · 0.8847 ± 0.0446 | 0.9619 · 0.9932 · 0.7881 |
| GradientBoosting | 0.9661 ± 0.0133 · 0.9926 ± 0.0038 · 0.9162 ± 0.0315 | 0.9390 · 0.9888 · 0.8860 |
| LogisticRegression | 0.9590 ± 0.0129 · 0.9912 ± 0.0037 · 0.8981 ± 0.0215 | 0.9141 · 0.9822 · 0.8496 |

Script: `scripts/02_ligand_data/kdm1a_step7_build_kdm1a_binder_model_local.py`.
Model object: `kdm1a_binder_model.joblib`.

### These numbers are not comparable to the sphere model's, and it would be wrong to present them side by side

Three reasons:

1. **Different task.** One binary target versus 132 simultaneous targets.
2. **Different data.** KDM1A alone has 5,209 binders against 944 non-binders —
   a well-populated, 85%-positive problem. The 132-protein matrix is 99% empty.
3. **Different difficulty.** A classifier on an 85%-positive single task has a
   PR-AUC no-skill floor around 0.85 already. PR-AUC 0.9932 against a 0.85
   floor is a much weaker result than the figure suggests.

The single-task model is useful as a sanity check that the KDM1A ligand data is
learnable at all. It is not evidence about the sphere model.

> **Correction, 26 November 2026.** An earlier draft of this repository carried
> a comparison table of chemprop single-task results (0.9515 single split,
> 0.9369 ± 0.0178 random CV, 0.9155 ± 0.0471 scaffold CV, with a CheMeleon
> transfer row). **Those numbers could not be traced to any file in the project
> record** and have been removed. The classical-ML table above is what the
> project actually contains. If the chemprop single-task run exists on Sockeye,
> its results file should be retrieved before any such table is restored.

## What the 67 zero-negative proteins mean for these metrics

67 of 132 proteins have no real non-binder measurement anywhere in ChEMBL,
BindingDB or the PDB — verified by recount against
`KDM1A_132proteins_training_matrix.csv`.

Synthetic decoys were generated for them (see `03-ligand-data.md`), and any
metric computed against decoy labels is reported as its own tier, never merged
with real-data performance. The decoy-generation script states this in its own
header: a decoy is an assumption, not a measurement.

Note the overlap with the 88 unscoreable tasks above. Proteins with one-sided
data are exactly the ones that cannot contribute a discrimination metric.

## Reproducing the evaluation

```
scripts/03_training/kdm1a132_step3_evaluate_and_select.py   # validation, strategy choice
scripts/03_training/kdm1a132_step4_final_retrain_and_test.py # locked test, run once
scripts/03_training/compute_val_metrics.py                   # per-strategy validation metrics
run_val_metrics_all_strategies.sh                            # driver for the above
```

**Do not re-run step 4 while iterating.** The reserved test set
(`kdm1a132_TEST_SET_RESERVED_scafstrat_DO_NOT_TOUCH.csv`, 4,443 rows × 133
columns) has been scored once. Scoring it repeatedly while tuning turns it into
a validation set and the 0.7597 stops meaning anything.

## Known discrepancy — do not paper over it

`MODEL_PERFORMANCE_BASELINE_PINNED.md` records that the test run scored **44**
tasks, but the local copy of the reserved test CSV yields only **35**
scoreable tasks. The local file therefore does not exactly match what ran on
Sockeye.

This is unresolved. It does not invalidate the 0.7597, which was computed on
the cluster against the file that was actually used there, but it does mean the
local test set cannot currently reproduce the reported figure. Resolve it by
pulling the authoritative test CSV and `FINAL_TEST_RESULTS.json` from Sockeye
before publishing any per-task analysis.

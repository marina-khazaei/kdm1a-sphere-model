# Stage 5 — Evaluation

How the model performs, and what the headline number does and does not say.

Source: `FINAL_TEST_RESULTS.json` and `WINNER.json` from
`kdm1a132_scafstrat_decoy_12580224/strategy_runs/` on Sockeye, retrieved
26 November 2026. Every figure below was computed from that file.

The file carries its own note:

> THIS IS THE ONLY TEST-SET EVALUATION IN THE WHOLE PROJECT. Report
> `macro_test_pr_auc` as the headline number.

---

## The headline

Strategy `8_ensemble_baseline`, scored once against the locked test set.

| Metric | Value |
|---|---|
| **Macro PR-AUC** | **0.7597** |
| Macro AUROC | 0.7265 |
| Macro MCC | 0.4230 |
| Macro F1 | 0.6213 |
| Tasks scored | 44 |
| Tasks skipped | 88 (single class in the test split) |

## Why the macro average understates the model

The macro average weights every task equally. One task had **2** test
compounds; another had **1,647**. Both count the same.

PR-AUC on two or five compounds is not a measurement — it is noise with a
number attached. Ten of the 44 scored tasks had fewer than ten test compounds:

| Task | n_test | PR-AUC |
|---|---|---|
| RNF168 | 2 | 0.500 |
| PXN | 2 | 0.500 |
| RIGI | 4 | 0.333 |
| CDKN1A | 5 | 0.200 |
| KHDRBS1 | 5 | 0.200 |
| CDC5L | 5 | 0.200 |
| MBD2 | 5 | 0.333 |
| EFTUD2 | 7 | 0.143 |
| HUWE1 | 7 | 1.000 |
| TET1 | 9 | 0.342 |

Note HUWE1 at 1.000 alongside EFTUD2 at 0.143, on seven compounds each. Those
two values differ by chance, not by model quality.

The **median** per-task PR-AUC across all 44 is **0.9253** — far above the
0.7597 mean, which is what a long tail of tiny tasks does to an average.

### Performance against test-set size

| Cohort | Tasks | Macro PR-AUC | Median |
|---|---|---|---|
| All scored | 44 | 0.7597 | 0.9253 |
| n_test ≥ 10 | 34 | 0.8729 | 0.9628 |
| n_test ≥ 20 | 26 | 0.8780 | 0.9600 |
| n_test ≥ 30 | 24 | 0.9060 | 0.9660 |
| n_test ≥ 50 | 20 | 0.9219 | 0.9697 |
| **n_test ≥ 100** | **11** | **0.9619** | **0.9713** |

The trend is monotonic. It is consistent with the model performing well
wherever there is enough data to tell, and the headline being limited by
evaluation power rather than by the model.

**Read this as context for 0.7597, not as a replacement for it.** Selecting
well-powered tasks after seeing the results is a form of selection, and the
cohorts above are not independent tests. The honest summary is: macro PR-AUC
is 0.7597; it is dominated by tasks too small to evaluate; on the eleven tasks
with 100+ test compounds it is 0.9619.

## The eleven best-powered tasks

| Task | n_test | PR-AUC | AUROC |
|---|---|---|---|
| RBBP4 | 103 | 0.9999 | 0.9902 |
| WDR5 | 306 | 0.9980 | 0.9819 |
| TAF1 | 106 | 0.9974 | 0.9485 |
| **KDM1A** | **922** | **0.9876** | **0.9491** |
| HDAC1 | 1,647 | 0.9745 | 0.9468 |
| IRAK1 | 116 | 0.9713 | 0.9414 |
| TBK1 | 414 | 0.9689 | 0.8931 |
| HDAC2 | 726 | 0.9630 | 0.9296 |
| HDAC5 | 353 | 0.9452 | 0.9340 |
| EHMT2 | 105 | 0.8976 | 0.8502 |
| BCR | 127 | 0.8775 | 0.8271 |

### KDM1A itself

The primary target, and the best-evidenced result in the evaluation:

| | |
|---|---|
| PR-AUC | **0.9876** |
| AUROC | 0.9491 |
| MCC | 0.7558 |
| F1 | 0.9629 |
| Test compounds | 922 |
| Rank among the 44 scored | 11th |

922 test compounds is a real evaluation, not a handful. Any statement about
how well this model predicts KDM1A binding should cite 0.9876, not the macro
0.7597 — the latter is an average over 132 proteins, most of which are not
KDM1A.

## Validation versus test

| | PR-AUC | Tasks |
|---|---|---|
| Validation, real tier (used in step 3 to select the strategy) | 0.8990 | 36 |
| Validation, macro across both tiers | 0.8935 | — |
| **Test, locked set, scored once** | **0.7597** | **44** |

Validation was used to choose the strategy, so it carries selection optimism.
Quote the test number.

## The PR-AUC baseline is still not computed

PR-AUC's no-skill baseline equals the positive-class prevalence, unlike
AUROC's fixed 0.5. **That baseline has not been computed**, because
`FINAL_TEST_RESULTS.json` records `n_test` per task but not the positive
count.

So 0.7597 — and 0.9876 for KDM1A — cannot yet be stated as "this much better
than chance". Computing it needs the authoritative test CSV
(`kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv`, in the job directory on
Sockeye), from which per-task prevalence can be counted directly.

Until then these are numbers for comparing future retrains against, not
absolute statements of quality.

## Resolved: the 44-versus-35 discrepancy

Earlier drafts flagged that the test run scored **44** tasks while the local
reserved test CSV yielded only **35**. **The cause is now known: they are two
different files.**

| | |
|---|---|
| Used on Sockeye | `kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv` |
| Held locally | `kdm1a132_TEST_SET_RESERVED_scafstrat_DO_NOT_TOUCH.csv` |

The local filename carries a `scafstrat` element the cluster one does not.
Comparing task membership confirms they are not the same split and neither is
a subset of the other:

- 34 tasks scoreable in both
- **10 scored on Sockeye but not scoreable locally** — CDC5L, EFTUD2, EML4,
  EPB41L3, HUWE1, KHDRBS1, PXN, RIGI, RNF168, RPL38
- **1 scoreable locally but not scored on Sockeye** — IKBKG

The reported metrics were computed on the cluster against the file that ran
there, so 0.7597 stands. But **the local file cannot reproduce it**, and any
per-task analysis must use the cluster copy. Retrieve
`kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv` before doing further work on
the test set.

## For context: the outside-sphere model

A separate model over a **1,164-protein** cytotoxicity / avoid-list network.
Job **12614967**, strategy `ensemble_baseline`.

| Tier | PR-AUC | Tasks |
|---|---|---|
| Real | 0.9029 | 398 |
| All | 0.9048 | 417 |
| Zero-negative | 0.9453 | 19 |

Plus AUROC 0.8774, MCC 0.5736, F1 0.8294 on the real tier.

The gap from the sphere model's 0.7597 is structural rather than a quality
difference, and the task-size analysis above shows why: 398 scoreable tasks
there against 44 here. A larger protein network has more data per task and
far less of the tiny-task noise that drags the sphere macro down.

## Single-task baselines

Classical machine learning on molecular descriptors, single KDM1A target.
Source: `kdm1a_model_metrics.csv`.

| Model | 5-fold scaffold-grouped CV (train) | Held-out scaffold test (20%) |
|---|---|---|
| | ROC-AUC · PR-AUC · BalAcc | ROC-AUC · PR-AUC · BalAcc |
| RandomForest | 0.9787 ± 0.0100 · 0.9956 ± 0.0023 · 0.8847 ± 0.0446 | 0.9619 · 0.9932 · 0.7881 |
| GradientBoosting | 0.9661 ± 0.0133 · 0.9926 ± 0.0038 · 0.9162 ± 0.0315 | 0.9390 · 0.9888 · 0.8860 |
| LogisticRegression | 0.9590 ± 0.0129 · 0.9912 ± 0.0037 · 0.8981 ± 0.0215 | 0.9141 · 0.9822 · 0.8496 |

Script: `scripts/02_ligand_data/kdm1a_step7_build_kdm1a_binder_model_local.py`.
Model: `kdm1a_binder_model.joblib`.

These are **not** comparable to the multi-task numbers: different task,
different data, and KDM1A's own data is about 85% positive, which puts the
PR-AUC no-skill floor near 0.85 before any model is fitted. PR-AUC 0.9932
against a 0.85 floor is a much weaker result than the figure suggests.

The useful comparison is like-for-like on KDM1A: RandomForest 0.9932 on its
held-out scaffold test, against the sphere model's **0.9876** on 922 test
compounds. The multi-task model matches a dedicated single-target classifier
on KDM1A while also covering 131 other proteins.

> **Correction, 26 November 2026.** An earlier draft cited chemprop single-task
> results (0.9515 single split, 0.9369 ± 0.0178 random CV, 0.9155 ± 0.0471
> scaffold CV, with a CheMeleon transfer row). Those figures matched no file in
> the project record and were removed. The table above is what the project
> actually contains.

## The 88 skipped tasks

Two-thirds of the model could not be evaluated at all: the test split held
only one class for those proteins, so no discrimination metric exists.

This overlaps heavily with the 67 proteins that have no real negative
measurements anywhere (see `03-ligand-data.md`). Proteins with one-sided data
cannot produce a two-sided test set.

It is a ceiling imposed by data availability, not a modelling failure — but it
does mean **the model is unvalidated on most of its outputs**. A high
probability from one of those 88 heads has no measured accuracy behind it.

## Reproducing the evaluation

```
scripts/03_training/kdm1a132_step3_evaluate_and_select.py    # validation, strategy choice
scripts/03_training/kdm1a132_step4_final_retrain_and_test.py # locked test, run once
scripts/03_training/compute_val_metrics.py                   # per-strategy validation
```

**Do not re-run step 4 while iterating.** The reserved test set has been
scored once. Scoring it repeatedly during tuning turns it into a validation
set and 0.7597 stops meaning anything.

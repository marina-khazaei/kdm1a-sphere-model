# Stage 5 — Evaluation

Test-set performance of the final model.

Source: `results/sphere_12580224_FINAL_TEST_RESULTS.json`
Script: `scripts/03_training/compute_prevalence_baseline.py`

## Rule

The reserved test set is scored **once**, after strategy selection. Scoring it
repeatedly during tuning would turn it into a validation set.

PR-AUC is reported against its no-skill baseline, which equals the
positive-class prevalence rather than a fixed 0.5. A PR-AUC without its
baseline cannot be read as better than chance.

## Headline

Strategy `8_ensemble_baseline`, locked test set.

| Metric | Value |
|---|---|
| Macro PR-AUC | 0.7597 |
| Macro AUROC | 0.7265 |
| Macro MCC | 0.4230 |
| Macro F1 | 0.6213 |
| Tasks scored | 44 of 132 |
| Tasks skipped (single class in test) | 88 |

Validation PR-AUC was 0.8990 over 36 tasks. Validation was used to select the
strategy, so the test figure is the one to quote.

## Per-task

The macro average weights a 2-compound task the same as a 1,647-compound one.
Median per-task PR-AUC is 0.9253.

| Cohort | Tasks | Macro PR-AUC |
|---|---|---|
| All scored | 44 | 0.7597 |
| n ≥ 30 | 24 | 0.9060 |
| n ≥ 100 | 11 | 0.9619 |

## Against the no-skill baseline

Computed from the locked test set (4,453 rows).

| | |
|---|---|
| Macro prevalence across 44 tasks | 0.4997 |
| Macro lift | 1.52× |
| Tasks strictly above their floor | 38 |
| Tasks exactly at their floor | 6 |
| Tasks below their floor | 0 |

**Interpretable cohort** — the 15 tasks with ≥10 compounds in both classes:
macro PR-AUC **0.9287** against a floor of **0.6433**, a **1.58× lift**.

| Task | pos / neg | floor | PR-AUC | lift |
|---|---|---|---|---|
| SLC16A1 | 18 / 46 | 0.281 | 0.8836 | 3.14× |
| ARAF | 25 / 36 | 0.410 | 0.9783 | 2.39× |
| NEK1 | 25 / 44 | 0.362 | 0.7263 | 2.00× |
| BCR | 64 / 63 | 0.504 | 0.8775 | 1.74× |
| IRAK1 | 73 / 43 | 0.629 | 0.9713 | 1.54× |
| HDAC5 | 223 / 130 | 0.632 | 0.9452 | 1.50× |
| RCOR1 | 21 / 10 | 0.677 | 0.9377 | 1.38× |
| POLRMT | 33 / 19 | 0.635 | 0.8502 | 1.34× |
| HDAC1 | 1,210 / 437 | 0.735 | 0.9745 | 1.33× |
| HDAC2 | 536 / 190 | 0.738 | 0.9630 | 1.30× |
| EHMT2 | 75 / 30 | 0.714 | 0.8976 | 1.26× |
| ACACA | 73 / 21 | 0.777 | 0.9706 | 1.25× |
| TBK1 | 334 / 80 | 0.807 | 0.9689 | 1.20× |
| KDM1A | 781 / 141 | 0.847 | 0.9876 | 1.17× |
| WDR5 | 276 / 30 | 0.902 | 0.9980 | 1.11× |

## KDM1A

| | |
|---|---|
| PR-AUC | 0.9876 |
| AUROC | **0.9491** |
| MCC | 0.7558 |
| F1 | 0.9629 |
| Test compounds | 922 |

KDM1A's test data is 85% positive, so PR-AUC has little headroom; AUROC
against a fixed 0.5 floor is the more informative figure for this target.

## Single-target baselines

Classical ML on molecular descriptors, KDM1A only
(`kdm1a_model_metrics.csv`, `kdm1a_step7_build_kdm1a_binder_model_local.py`).

| Model | 5-fold scaffold CV, ROC-AUC | Held-out scaffold test, ROC-AUC |
|---|---|---|
| RandomForest | 0.9787 ± 0.0100 | 0.9619 |
| GradientBoosting | 0.9661 ± 0.0133 | 0.9390 |
| LogisticRegression | 0.9590 ± 0.0129 | 0.9141 |

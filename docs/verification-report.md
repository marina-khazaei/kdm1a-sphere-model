# Verification report

Every quantitative claim in this repository was re-derived from source files
on **26 November 2026**. This records what was checked, how, and what failed.

| | |
|---|---|
| Figures cross-checked against source | **45** |
| Claims retracted on re-examination | **2** (items 11–12 below) |
| Mismatches | **0** |
| Committed scripts executed end to end | **8 of 8 passed** |
| Committed `.py` files parsing | all |
| Committed `.sh` / `.slurm` syntactically valid | all |
| Blocking audit findings | 0 |

Re-run the checks with the scripts in `scripts/`; each one prints the numbers
quoted in the documentation.

---

## Verified against source files

**Training matrix** (`KDM1A_132proteins_training_matrix.csv`) — 29,512 rows ×
137 columns, 132 protein columns, KDM1A last; 28,572 positives, 10,797
negatives, 3,856,215 empty cells; KDM1A 5,209 binders / 944 non-binders; 14
rows with no SMILES; 67 proteins with no real negatives.

**Build summary** (`multitask_build_summary.csv`) — 428,013 raw rows, 293,346
unique molecules, 1,721 targets, 0 conflicts dropped.

**Decoys** (`kdm1a132_decoy_labels.csv`) — 1,708 rows, 1,203 unique
structures, 59 of 67 target proteins covered.

**Protein tiers** — 132 rows; 51 Primary, 80 Secondary, 1 seed.

**Test results** (`results/sphere_12580224_FINAL_TEST_RESULTS.json`) — macro
PR-AUC 0.7597, AUROC 0.7265; 44 scored, 88 skipped; KDM1A PR-AUC 0.9876,
AUROC 0.9491, n = 922.

**Prevalence baseline**, recomputed from the locked test set (4,453 rows) —
macro prevalence 0.4997; 0 tasks below their own floor; 6 exactly at it; 15
interpretable tasks with macro PR-AUC 0.9287 against a 0.6433 floor.

**Screening output** — 52,588 compounds; correlation of
`mean_probability_all` with the decoy-only heads +0.5814 and with the
data-backed heads −0.0211; 44 always-on and 33 always-off heads.

**Conservation** — 132 rows; 83 Strong, 39 Moderate, 10 Weak; co-orthologues
in 30.

**FAD contacts**, re-run against the cached structures — 6X0 in 5LHH at
3.40 Å with 29 pairs under 4 Å; TCA in 2XAJ at 1.50 Å (covalent control).

## Errors found and corrected during verification

Listed because they were real, and because each was found by checking rather
than by reading.

| # | Error | Correction |
|---|---|---|
| 1 | A chemprop single-task comparison table (AUC 0.9515, 0.9369, 0.9155) | **Traceable to no file in the project.** Removed; replaced with the verified classical-ML baselines from `kdm1a_model_metrics.csv` |
| 2 | The real sphere-model test metrics were absent entirely | Added: PR-AUC 0.7597 and the full per-task breakdown |
| 3 | Unique molecules stated as 293,396 | **293,346** |
| 4 | Outside-sphere model described as 1,166 proteins | **1,164** |
| 5 | Decoys described as 10 per binder across 67 proteins | **1,708 decoys over 59 proteins; 8 received none** |
| 6 | Four proteins reported as unevidenced | Gene-symbol join failure. RIGI, VARS1, GCN1 are recorded under **DDX58, VARS, GCN1L1**; KDM1A is the seed |
| 7 | "Every task beat the no-skill baseline" | **38 of 44 strictly above, 6 exactly at it, 0 below** |
| 8 | CNOT12 described as a tier-vs-matrix discrepancy; then as non-existent | Both wrong. Tier file, matrix and screening output are **identical**; the **conservation results** differ, holding CNOT12 and lacking TNKS1BP1 |
| 9 | The screening document named a prep script that does not exist under that name | Corrected to the real filename |
| 10 | Two `.py` files could not be parsed | Colab `!pip` magic; commented out, dependency moved to `environment.yml` |

| 11 | The 132 described as selected by ligand-data availability | **Retracted.** The supporting test used `multitask_target_columns.txt`, a different build lacking KDM1A and HDAC1. The exclusion rule is not recoverable |
| 12 | 428,013 measurements / 1,721 targets presented as the matrix's provenance | Relabelled: that summary describes a broader intermediate build whose per-protein counts differ from the final matrix |

Items 1, 6, 8 and 11 are the ones that mattered: the first would have overstated
performance by roughly 0.2 AUC, the second would have removed three
evidence-backed proteins, and the third was a correction that over-corrected.

## Scripts executed

| Script | Result |
|---|---|
| `validate_proximity_metric.py` | PASS — reproduces the positive-control failure |
| `compute_prevalence_baseline.py` | PASS — reproduces the 1.58× lift |
| analyse_per_protein_columns.py *(companion repository)* | PASS — reproduces r = +0.58 / −0.02 |
| rerank_hits_on_protein_subset.py *(companion repository)* | PASS — runs on all 52,588 hits |
| check_fad_contacts.py *(companion repository)* | PASS — reproduces 3.40 Å / 29 pairs |
| check_repo.py *(repository tooling, maintained separately)* | PASS — 0 blocking findings |
| build_preview.py *(repository tooling, maintained separately)* | PASS |
| scan_project.py *(repository tooling, maintained separately)* | PASS |

## Not verified, and why

| Item | Reason |
|---|---|
| Outside-sphere scores on the hits | Job never submitted. Needs a GPU on Sockeye |
| Boltz-2 results | Pipeline blocked; no results exist |
| TM-vec results | Never run |
| The 88 unscoreable task heads | No test data with both classes; needs cross-validated retraining |
| The intermediate count after evidence filtering | Never recorded; the final rule is verified |
| 25 of 29 manual-review flags | Need the supporting publications read — scientific judgement |
| Database access dates | Never recorded; unrecoverable |

Nothing in this repository reports a result from this list.

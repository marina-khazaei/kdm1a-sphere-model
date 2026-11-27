# Validation plan

What is currently unvalidated, what each gap needs, and what it costs. Ordered
by value per unit of effort.

The aim is to close these before the repository is shared, rather than to
document them as caveats.

---

## Why no retraining is needed to narrow the protein set

The screen wrote **all 132 per-protein probabilities** into the hit file
(`ALL_hits_808_chunks.csv`, 52,588 rows × 137 columns). Restricting attention
to a subset of proteins is therefore a column operation on existing output, not
a reason to retrain.

The re-ranking script in the companion repository does this: drop the
columns you do not want, recompute the mean and the above-threshold count over
the rest, re-rank.

**One limit, stated plainly.** The hit file contains only compounds that passed
`mean over all 132 > 0.5` AND `KDM1A ≥ 0.5`. A compound that would pass a
*subset* filter but failed the full-132 filter is not in the file and cannot be
recovered without re-screening the library. Re-ranking within the hits is
sound; the result is a conservative subset, not a reconstruction of what a
subset-trained model would have found.

For choosing compounds to take into structural work, that is sufficient.

---

## 1. Outside-sphere check — the decisive test

**Status: not run. Runnable now. Highest value in the project.**

Hits were selected on mean predicted binding across the 132, so broad scoring
there is guaranteed by construction. Whether those compounds are *selective*
for this protein set, or simply broad binders, is unresolved — and it is the
one claim the project most needs.

The test: score the same 52,588 compounds against the 1,164-protein
outside-sphere model and compare the distributions.

| | |
|---|---|
| Script | the outside-sphere SLURM job, in the companion repository |
| Helper | the combine script, in the companion repository |
| Checkpoints | `new_dataset_multistrategy_12604420/ensemble_baseline/model_{0,1,2}/best.pt` |
| Compute | 1 GPU, inference only, no training |
| Expected runtime | minutes to ~1 hour for 52,588 compounds |

Adapted from the existing 161M-hits version; only the input path, output
directory, walltime and memory changed.

### Pre-flight check

Run this before submitting — the job exits early if anything is missing, but
checking first avoids a wasted queue wait:

```bash
ls -la /scratch/st-hkilgo01-1/mkhaza01/enamine_real_db/1.6B_hits/ALL_hits_808_chunks.csv
ls -la /scratch/st-hkilgo01-1/mkhaza01/outside_recalibrate_13149881/protein_qc_table.csv
ls -la /scratch/st-hkilgo01-1/mkhaza01/new_dataset_multistrategy_12604420/ensemble_baseline/model_*/best.pt
ls -la "/scratch/st-hkilgo01-1/marinakhazaei/outside sphere/combine_hits_with_outside_sphere.py"
```

The fourth is the one most likely to be missing — upload the combine script into that directory first. Note the
space in the directory name; keep it quoted.

### What the output supports

`final_shortlist_both_models.csv` gives, per compound:
`KDM1A_probability`, `mean_probability_all` (inside), `outside_mean_probability`,
`outside_tierA_mean`, and `outside_mean_pctile` — the compound's percentile
within the hit list for outside-sphere binding.

A compound with a high inside mean and a **low** outside percentile is the
profile the project is looking for. If no such separation exists, that is also
a result, and an important one.

Nothing is dropped by the script; it annotates.

## 2. Boltz-2 — blocked on a one-line fix

**Status: blocked. Cheap to unblock.**

The Boltz submission script on Sockeye (not copied into this repository)
fails with `PS1: unbound variable` — an activation script
reads `$PS1` under `set -u`, and `$PS1` is unset in a non-interactive job.

```bash
set +u
source <activation>
set -u
```

Then run **CC-90011**, a clinical KDM1A inhibitor, as a positive control before
anything else. If a known clinical inhibitor does not score sensibly, the
pipeline is misconfigured and no downstream result means anything.

Cost: minutes for the patch, one short GPU job for the control.

## 3. The 88 unvalidated task heads

**Status: unvalidated. Needs a retrain to resolve properly.**

Only 44 of 132 heads could be scored on the test set; the rest had a single
class in the test split. Of those 44, only 15 have ≥10 compounds in both
classes.

This is a data-availability ceiling, not a modelling fault, but it does mean
most outputs have no measured accuracy.

Two ways to narrow it, in order of cost:

**(a) Cross-validated evaluation instead of one split — no new data.**
A single 70/15/15 split gives each task one chance to receive both classes.
k-fold cross-validation gives it k chances, so many of the 88 would become
scoreable at least once. This requires retraining k times (~1h 10m each) but
needs no new measurements and does not touch the locked test set.

**(b) More measured negatives.** 67 proteins have no measured non-binder
anywhere in ChEMBL, BindingDB or the PDB. Only new data fixes that.

Recommendation: (a), reported alongside the existing single-split numbers
rather than replacing them.

## 4. Lower priority

| Item | Status | Needs |
|---|---|---|
| TM-vec structural orthology | 5 scripts written, never run | GPU job; `tmvec_env` exists |
| 132 per-protein hit columns | **Resolved 26 Nov 2026** | — |
| 28 `manual_review_flag` entries | Unresolved | Reading the supporting publications — scientific judgement |
| Intermediate count after evidence filtering | Never recorded | Nothing — the final rule is verified |
| PR-AUC prevalence baseline | **Resolved 26 Nov 2026** | — |
| 44-vs-35 test-set discrepancy | **Resolved 26 Nov 2026** | — |
| CNOT12 discrepancy | **Withdrawn — did not exist** | — |

The per-protein hit columns are the cheapest unexplored material in the
project: 52,588 compounds × 132 proteins of existing output that has never been
looked at beyond the mean and the KDM1A column.

## 5. Suggested order

1. Upload the helper script, run the pre-flight check, submit the
   outside-sphere job. *Hours, and it settles the central question.*
2. Patch Boltz, run the CC-90011 control. *Hours.*
3. ~~Analyse the 132 per-protein columns.~~ **Done** — see
   the per-protein column analysis in the companion repository. It found the selection
   criterion was driven by the decoy-trained heads, and produced a shortlist
   re-ranked on the 15 validated heads.
4. Decide on cross-validated evaluation for the 88 heads. *~6 GPU-hours for
   5-fold.*
5. Resolve the 28 review flags. *Reading time.*

Steps 1–3 need no new data and no retraining.

# Stage 4 — Training the sphere model

Scripts: `scripts/03_training/`
Final model: SLURM job **12580224**, 13 August 2026

---

## The model

A multi-task graph neural network in chemprop v2, built on **CheMeleon**
pretrained message passing.

A molecule is represented as a graph of atoms and bonds. Messages pass along
that graph to build a learned representation of the whole structure. On top
sits one shared network with **132 output heads**, one per protein, each a
binary classifier. One molecule in, 132 probabilities out.

Multi-task rather than 132 separate models, because most proteins have very
little data of their own — 67 have no real negatives at all. Sharing a
representation lets the sparse tasks borrow from the dense ones.

---

## The split, and why it is not an ordinary one

`kdm1a132_step1c_scaffold_stratified_split.py`

Chemprop's built-in `SCAFFOLD_BALANCED` split prevents chemical leakage but
knows nothing about 132 per-task labels. A plain stratified split balances
labels but leaks near-identical molecules between train and test. This split
does both at once.

**Grouping.** Every ligand gets a Bemis–Murcko scaffold. All ligands sharing a
scaffold are one atomic unit — a whole scaffold group goes to train, val or
test, never split across two. Without this, a model can memorise a scaffold in
training and appear to generalise when it is really recognising a near-twin.

**Stratification.** Groups are then assigned by iterative stratification
(Sechidis et al. 2011), adapted to operate on *groups* rather than individual
ligands: each group's label footprint is its members' labels across all 132
tasks. At each step the algorithm finds the (task, class) combination currently
hardest to satisfy — the one with fewest remaining groups containing it — and
assigns the best-matching group to whichever split most needs it. Target
proportions 70/15/15 by row count.

The point is to maximise how many of the 132 tasks end up with **both a
positive and a negative example in validation and test**, without ever breaking
a scaffold. With 67 zero-negative proteins and a very sparse matrix, a naive
split leaves many tasks unscoreable.

This is the most technically careful part of the pipeline and is worth
presenting as such.

---

## Strategy comparison

`kdm1a132_step2_run_all_strategies.py`, `kdm1a132_custom_losses.py`

The matrix is heavily imbalanced — 28,572 positives against 10,797 negatives,
unevenly distributed across tasks. Rather than assume a fix, several were run
and compared. The outside-sphere model tried ten: `baseline`, `binary_mcc`,
`oversampled_bce`, `oversampled_mcc`, `task_weighted`, `custom_pos_weight`,
`focal_loss`, `ensemble_baseline`, `oversampled_weighted`, `task_weighted_mcc`.

Selection: `kdm1a132_step3_evaluate_and_select.py`.
Final retrain on the chosen strategy: `kdm1a132_step4_final_retrain_and_test.py`.

### How it went

Training the 132-task model did not work first time. On **6 August 2026**
roughly twelve consecutive `chemeleon_multitask` jobs failed, including an
out-of-memory at 15 minutes and two longer failures at 48 and 51 minutes. The
successful approach came five days later as the `multistrategy` runs.

| Job | Date | Result |
|---|---|---|
| 12516110 – 12526437 | 6 Aug | ~12 failures |
| 12566925 | 11 Aug | completed, 9h 08m |
| 12572852 | 12 Aug | completed, 1h 02m |
| 12572180, 12573596 | 12 Aug | `rerun_failed`, recovering individual strategies |
| **12580224** | **13 Aug** | **final model, 1h 10m** |

---

## The checkpoint

```
/scratch/st-hkilgo01-1/mkhaza01/kdm1a132_scafstrat_decoy_12580224/
  strategy_runs/final_model/lightning_logs/version_0/checkpoints/
    epoch=5-step=1938.ckpt
```

Epoch 5. This is the checkpoint behind every screening result in this
repository.

The job name — `kdm1a132_scafstrat_decoy` — records the two choices: scaffold-
stratified split, decoy-augmented labels.

**It lives on scratch**, which is purged on a schedule. It should be copied to
`/arc/project/`, which is not. Nothing else in this repository can be
reproduced without it short of retraining.

---

## Evaluation

Moved to [`05-evaluation.md`](05-evaluation.md), which carries the verified test
metrics: **PR-AUC 0.7597**, AUROC 0.7265, MCC 0.4230, F1 0.6213, with **44 of
132 tasks scoreable**.

> **Correction, 26 November 2026.** This section previously carried a chemprop
> single-task comparison table (0.9515 / 0.9369 ± 0.0178 / 0.9155 ± 0.0471, with
> a CheMeleon transfer row). Those figures could not be traced to any file in
> the project record and have been removed. The verified classical-ML baselines
> from `kdm1a_model_metrics.csv` are in `05-evaluation.md` instead.

Best chemprop hyperparameters from the 24-task grid search
(jobs 12001140_0–23, 30 June 2026): `d_h=500, depth=3, dropout=0.1,
aggregation=sum`.

## Task order — do not reorder

The 132 output heads are in a fixed order, defined by `TASK_COLS` in
`scripts/04_screening/kdm1a132_predict_inference.py`, with **KDM1A last**.

Every downstream script imports that list rather than redefining it. Reordering
it would silently mislabel every per-protein probability in every result file,
with no error raised.

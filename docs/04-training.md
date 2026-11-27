# Stage 4 — Training

Trains one multi-task model over all 132 proteins.

Scripts: `scripts/03_training/`
Final model: SLURM job **12580224**

## Rule

chemprop v2 with CheMeleon pretrained message passing: one shared molecular
representation, **132 binary output heads**, one per protein. Multi-task
rather than 132 separate models, because most proteins have little data of
their own and sharing a representation lets sparse tasks borrow from dense
ones.

## The split

`kdm1a132_step1c_scaffold_stratified_split.py`

**Rule:** Bemis–Murcko scaffold groups are atomic — a whole group goes to
train, validation or test and is never divided. Groups are then assigned by
iterative stratification operating on groups rather than individual molecules,
targeting 70/15/15 by row count and maximising how many of the 132 tasks
receive both classes in validation and test.

Scaffold atomicity prevents a model memorising a scaffold in training and
appearing to generalise when it is recognising a near-twin.

Reserved test set: `kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv`, 4,453 rows.

## Strategy selection

Ten class-imbalance strategies were run and compared: `baseline`,
`binary_mcc`, `oversampled_bce`, `oversampled_mcc`, `task_weighted`,
`custom_pos_weight`, `focal_loss`, `ensemble_baseline`,
`oversampled_weighted`, `task_weighted_mcc`.

Selection on validation (`kdm1a132_step3_evaluate_and_select.py`), final
retrain on the winner (`kdm1a132_step4_final_retrain_and_test.py`).
Winner: `8_ensemble_baseline`.

Hyperparameters from a 24-task grid search (jobs 12001140_0–23):
`d_h=500, depth=3, dropout=0.1, aggregation=sum`.

## Checkpoint

```
/arc/project/st-hkilgo01-1/mkhaza01/checkpoints/epoch=5-step=1938.ckpt
```

108 MB, epoch 5. Every result in this repository comes from this checkpoint.

## Task order

The 132 heads are in a fixed order defined by `TASK_COLS` in
`scripts/04_inference/kdm1a132_predict_inference.py`, **with KDM1A last**.
Import that list; never redefine it. Reordering mislabels every per-protein
probability with no error raised.

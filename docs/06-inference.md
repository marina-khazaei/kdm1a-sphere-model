# Stage 6 — Inference

Scores new compounds against the 132 proteins.

Script: `scripts/04_inference/kdm1a132_predict_inference.py`

## Rule

Import `TASK_COLS` from the inference script; never retype or reorder it. The
model emits a bare 132-element vector with no names attached, and `TASK_COLS`
is what maps position to protein, **with KDM1A last**. Reordering it relabels
every probability in every output file and raises no error.

## Requirements

| | |
|---|---|
| Checkpoint | `/arc/project/st-hkilgo01-1/mkhaza01/checkpoints/epoch=5-step=1938.ckpt` |
| CheMeleon cache | `~/.chemprop/chemeleon_mp.pt` (downloaded on first use) |
| Environment | `environment.yml` |

The checkpoint is not committed — 108 MB.

## Input and output

Input: SMILES, one per line, or a CSV with a SMILES column.

Output, one row per molecule:

| Column | Meaning |
|---|---|
| `smiles` | as supplied |
| `mean_probability_all` | mean across all 132 heads |
| `wins_over_50pct` | how many heads exceeded 0.5 |
| `KDM1A_probability` | the KDM1A head |
| 132 named columns | one per protein, in `TASK_COLS` order |

## Reading the output

Applied to a random commercial library, about 24% of compounds clear
KDM1A ≥ 0.5, so that threshold is a floor rather than a prediction.

`mean_probability_all` is useful for selecting a subset but spans only
0.50–0.57 within one, so it cannot order compounds. Rank on
`KDM1A_probability` or on individual protein columns.

Per-head confidence is not uniform: 67 heads were trained against synthetic
decoys and 44 of 132 were scoreable on the test set. `05-evaluation.md` lists
the 15 with measured accuracy.

## CXSMILES

Enamine SMILES carry a trailing enhanced-stereochemistry block such as
`|&1:5,7|`. RDKit parses it correctly — do not strip it. It contains commas,
so use a real CSV parser rather than splitting on `,`.

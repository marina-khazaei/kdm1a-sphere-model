# Stage 6 — Scoring new compounds

How to use the trained model on molecules it has never seen.

## What you need

| | |
|---|---|
| Checkpoint | `/arc/project/st-hkilgo01-1/mkhaza01/checkpoints/epoch=5-step=1938.ckpt` |
| CheMeleon cache | `~/.chemprop/chemeleon_mp.pt` (downloaded on first use) |
| Environment | `environment.yml` — chemprop 2.3.1, RDKit 2026.3.4, torch 2.5.1 |
| Entry point | `scripts/04_inference/kdm1a132_predict_inference.py` |

The checkpoint is not committed: it is 108 MB and it is the project's main
asset. A second copy remains on Sockeye scratch, which is purged periodically —
the `/arc/project` path above is the durable one.

## The task order — the one thing that silently breaks everything

`kdm1a132_predict_inference.py` defines `TASK_COLS`, the fixed order of the 132
output heads, **with KDM1A last**.

```python
from kdm1a132_predict_inference import TASK_COLS   # import it
TASK_COLS = ["ABCD3", "ACACA", ...]                # never do this
```

The model emits a bare 132-element vector with no names attached. `TASK_COLS`
is what maps position to protein. Retyping or reordering it relabels every
probability in every output file, and nothing raises an error — the numbers
stay plausible and refer to the wrong proteins. Every downstream script in both
repositories imports the list rather than redefining it.

## Input and output

Input: a file of SMILES, one per line, or a CSV with a SMILES column.

Output: one row per molecule with

| Column | Meaning |
|---|---|
| `smiles` | as supplied |
| `mean_probability_all` | mean across all 132 heads |
| `wins_over_50pct` | how many of the 132 exceeded 0.5 |
| `KDM1A_probability` | the KDM1A head |
| 132 named columns | one per protein, in `TASK_COLS` order |

## Interpreting the numbers

**0.5 is a floor, not a prediction.** Across a random commercial library about
24% of compounds clear KDM1A ≥ 0.5. Used alone it removes very little.

**The mean selects, then stops discriminating.** In the 1.6B screen the
mean-across-132 criterion did essentially all of the filtering, but every
compound that passed scored between 0.50 and 0.57. Inside a selected set the
column is nearly flat and cannot rank anything. Order on `KDM1A_probability`
or on individual protein columns.

**Per-protein confidence is not uniform.** 67 of the 132 heads were trained
against synthetic decoys rather than measured negatives, and only 44 heads
were scoreable on the test set. A high probability on a decoy-trained head is
weaker evidence than the same number on a data-rich head. `docs/03-ligand-data.md`
lists which proteins are in which tier.

## CXSMILES from Enamine

Enamine SMILES carry a trailing enhanced-stereochemistry block such as
`|&1:5,7|`. Two things follow:

- **RDKit parses it correctly.** Do not strip it. This was tested, not assumed.
- **It contains commas**, so splitting a CSV line on `,` corrupts rows. Use a
  real CSV parser.

## At scale

For large libraries, see kdm1a132_predict_chunk.py and
sockeye_real_db_predict_array.slurm in the companion repository `kdm1a-condensate-project`. The pattern
that matters: score in chunks, write a `.stats.json` per chunk, and have each
task skip when its stats file already exists, so a resubmit never redoes
finished work.

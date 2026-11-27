# Provenance

Which compute job produced which output.

## Rule

`sacct` is the authoritative run record, not file timestamps — copying a file
changes its date. Every result in this repository traces to a job listed
below.

## Jobs

| Job | Date | What it produced |
|---|---|---|
| 12001140_0–23 | 30 Jun 2026 | Hyperparameter grid search, 24 tasks |
| 12516110 – 12526437 | 6 Aug 2026 | Multi-task training attempts that failed, including an out-of-memory |
| 12566925 | 11 Aug 2026 | Completed run, 9h 08m |
| 12572852 | 12 Aug 2026 | Completed run, 1h 02m |
| 12572180, 12573596 | 12 Aug 2026 | Strategy reruns |
| **12580224** | **13 Aug 2026** | **Final 132-protein model**, 1h 10m. Checkpoint `epoch=5-step=1938.ckpt` |
| 12604420 | 13 Aug 2026 | Outside-sphere model (1,164 proteins), ensemble checkpoints |
| 12614967 | 16 Aug 2026 | Outside-sphere final test |

## Re-deriving this table

```bash
sacct -X -u $USER -S 2026-06-01 \
      --format=JobID,JobName%40,State,Elapsed,Start,End
```

`sacct -X` lists one row per job rather than per step.

## Scope

This repository covers model development. Screening, conservation and
downstream analysis jobs are recorded in the companion repository
`kdm1a-condensate-project`.

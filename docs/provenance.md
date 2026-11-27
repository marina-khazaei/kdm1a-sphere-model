# Provenance — which job produced what

Every result in this repository traces to a SLURM job. This table was built from
`sacct`, which is the cluster's own record of what actually executed, rather
than from file timestamps.

Output directories on Sockeye are named after the job ID that wrote them, so the
mapping is direct.

---

## The jobs that matter

| Date | Job ID | Name | Outcome | What it produced |
|---|---|---|---|---|
| 30 Jun 2026 | 12001140_0–23 | `chemeleon_grid` | all 24 completed | hyperparameter grid for the single-task KDM1A model |
| 30 Jun 2026 | 12001141 | `chemeleon_final` | completed, 11 min | final single-task KDM1A model |
| 30 Jun 2026 | 12017261 | `enamine_screen` | completed, 46 min | first Enamine screen (single-task era) |
| 11 Aug 2026 | 12566925 | `chemeleon_multistrategy` | completed, **9h 08m** | strategy comparison across imbalance-handling approaches |
| 12 Aug 2026 | 12572852 | `chemeleon_multistrategy` | completed, 1h 02m | second strategy pass |
| 12 Aug 2026 | 12572180, 12573596 | `kdm1a132_rerun_failed` | completed | recovery of strategies that had failed |
| **13 Aug 2026** | **12580224** | `kdm1a132_scafstrat_decoy` | completed, 1h 10m | **the final 132-protein model.** Checkpoint: `kdm1a132_scafstrat_decoy_12580224/strategy_runs/final_model/lightning_logs/version_0/checkpoints/epoch=5-step=1938.ckpt` |
| 13 Aug 2026 | 12581241 | `new_dataset_multistrategy` | completed, 45 min | outside-sphere, first pass |
| **13 Aug 2026** | **12604420** | `new_dataset_multistrategy` | completed, **10h 21m** | **the 1,164-protein outside-sphere ensemble.** Three checkpoints at `new_dataset_multistrategy_12604420/ensemble_baseline/model_{0,1,2}/best.pt` |
| 16 Aug 2026 | 12614967 | `new_dataset_final_test` | completed, 11 min | held-out test for the outside-sphere model |
| 16 Aug 2026 | 12615180 | `enamine_step1_prep` | completed, 26 min | Enamine preparation |
| Oct 2026 | 13438692 | — | completed | 4.77M-compound inference run |
| Oct 2026 | 13149881 | `outside_recalibrate` | completed | per-protein QC thresholds (`protein_qc_table.csv`) |
| Nov 2026 | 13957451 | `prep_1p6B` | completed, 3h 13m | decompressed and split the 1.6B file into 808 chunks |
| Nov 2026 | 13957456 | `launch_1p6B` | completed, 16 s | dependency job; counted chunks and submitted the array |
| **Nov 2026** | **13958461** | `real_db_predict` | **808/808 completed** | **the 1.6-billion-compound screen** |

---

## Failures worth knowing about

These are in the record and explain gaps in the timeline.

**June 2026 — `chemeleon_kdm1a`.** Several failures before the first successful
run, including one at 39 minutes.

**6 August 2026 — `chemeleon_multitask`.** Roughly twelve consecutive failures
across the day, including an out-of-memory at 15 minutes and two long failures
at 48 and 51 minutes. The 132-protein multi-task training did not work on the
first approach; the `multistrategy` runs five days later are the successful
version.

**16 August 2026 — `enamine_step2_predict`.** Array tasks failed immediately.

**November 2026 — the 1.6B array.** Four tasks (641, 645, 651, 653) were held by
SLURM with "user env retrieval failed requeued held" and had to be released with
`scontrol release`. They then ran normally. This is a cluster-side transient,
not a pipeline fault — worth knowing because the array otherwise appears stalled
at 804/808.

---

## Which scripts actually ran

Python bytecode caches are direct evidence a module was imported and executed.
Present in `__pycache__`:

- analyze_kdm1a_hits.py *(companion repo)*
- `kdm1a132_step3_evaluate_and_select.py`
- `kdm1a132_step4_final_retrain_and_test.py`
- make_shortlist.py *(companion repo)*
- kdm1a132_predict_chunk.py *(companion repo)*

For the rest, the job names in the table above are the better evidence. Where a
script has several versions (for example four of
`kdm1a_step9_remine_nonbinders_*`), the repository keeps the one matching the
job that produced results and notes the others as superseded.

---

## How to re-derive this table

```bash
sacct -u mkhaza01 --starttime 2026-06-01 \
      --format=JobID,JobName%30,State,Start,Elapsed -X
```

`-X` reports allocations only, hiding the `.batch` and `.extern` sub-steps that
otherwise triple every row.


---

> **Scope note.** This repository covers model development only.
> Scripts named above that belong to screening, analysis or conservation
> live in the companion repository `kdm1a-condensate-project`; they are
> intentionally absent here.

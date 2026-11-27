# Implications for the existing models, and a revision plan

**Date:** 26 November 2026

**Headline: no retraining is required.** The audit changes one protein's tier
label and removes nothing from the set, so every model input is unaffected.

---

## 1. What the proposed change touches

The only change is CDKN1A, Primary → Secondary. CDKN1A remains in the set.

| Component | Affected? | Why |
|---|---|---|
| Training matrix (29,512 × 132) | **No** | Columns are gene symbols; tier is not an input |
| Model output dimensions (132 heads) | **No** | Protein count unchanged |
| `TASK_COLS` ordering | **No** | No protein added or removed |
| Trained checkpoint | **No** | Nothing it learned from changed |
| Dataset construction scripts | **No** | They key on the protein list, not the tier |
| Training configuration | **No** | — |
| Evaluation procedure | **No** | — |
| Test results (PR-AUC 0.7597, KDM1A 0.9876) | **No** | Still valid as reported |
| Screening results (52,588 hits) | **No** | Produced by the unchanged checkpoint |
| Comparability with previous results | **Preserved** | Nothing to compare against differently |

Tier is **descriptive metadata**. It appears in `kdm1a132_protein_tier.csv`
and in reporting; it is not read by the model, the matrix builder, or the
inference path.

**Conclusion: documentation-only change. No recomputation, no GPU time.**

## 2. What would have forced retraining, and did not happen

Had the audit removed proteins, the consequences would have been substantial.
Recorded here so the reasoning is on file if a future audit does justify
removals.

Removing *n* proteins would require:

1. Rebuilding the training matrix with 132 − *n* columns.
2. Regenerating decoys — the DUD-E matching draws from the library given the
   remaining binders, so removals change which decoys are produced.
3. Re-running the scaffold-grouped stratified split. The split optimises for
   how many tasks get both classes in validation and test; changing the task
   set changes the assignment, so the existing splits could not be reused.
4. Retraining (~1h 10m GPU) and re-running strategy selection.
5. Re-scoring the test set — **once only**.
6. Re-screening 1.6 billion compounds (~500 GPU-hours) for any hit list to
   remain valid.
7. Treating all published numbers as superseded, since the output space would
   differ.

That is roughly 500 GPU-hours and a full invalidation of the current hit list.
It is the correct price if the evidence demands it — and the audit found it
does not.

## 3. Separately: things that do affect the model, found during the audit

None follows from the protein list. All are pre-existing and already
documented.

| Finding | Effect | Where documented |
|---|---|---|
| 66–67 proteins have no real negatives | Their heads train on decoys; performance unmeasurable against real data | `03-ligand-data.md`, `05-evaluation.md` |
| 8 zero-negative proteins received no decoys at all | Those heads have no negatives of any kind | `03-ligand-data.md` |
| 88 of 132 heads unscoreable on test | Most outputs unvalidated | `05-evaluation.md` |
| Only 15 tasks have ≥10 in both classes | The interpretable cohort is 11% of outputs | `05-evaluation.md` |
| CNOT12 in the tier file, absent from the matrix | 132 vs 131 discrepancy | `00-protein-set.md` |

The CNOT12 case is worth a decision: it is in the protein set but has no
column in the training matrix, so the model has 132 heads covering a set of
132 of which one is not actually represented. Confirm whether CNOT12 was
intentionally dropped at matrix-build time.

## 4. Revision plan

### Approved by the audit — documentation only, no compute

| Step | Action | Status |
|---|---|---|
| 1 | Record the proximity-metric finding in the repositories | **Done** |
| 2 | Add the per-protein audit table | **Done** |
| 3 | Produce the revised tier file alongside the original | **Done** |
| 4 | State evidence depth as a limitation | **Done** |
| 5 | Apply CDKN1A reclassification to the tier file | **Awaiting your approval** |
| 6 | Document the 120 → 132 rule | **Needs your input** |
| 7 | Resolve the 28 manual-review flags | **Needs your input** |
| 8 | Note why GCN1, RIGI, VARS1 bypassed compartment scoring | **Needs your confirmation** |

### If you later decide the list must change

Run as a parallel version; never overwrite.

```
models/
├── v1_132proteins/        # current - frozen, never modified
│   ├── checkpoint, matrix, splits, results
└── v2_<n>proteins/        # any revision
    ├── rebuilt matrix, regenerated decoys, new splits
    └── results, compared against v1 on shared tasks
```

Rules for such a revision:

1. **Freeze v1 entirely.** The existing checkpoint, matrix, splits, test set
   and results stay byte-identical.
2. **Rebuild from the matrix stage**, not from the trained model.
3. **Regenerate decoys** — do not reuse v1's.
4. **Re-run the split** — do not reuse v1's assignments.
5. **Score the new test set once.** Do not iterate against it.
6. **Compare only on tasks present in both versions**, and report the
   intersection size alongside any comparison.
7. **Re-screen before using any hit list** produced by the new model.

Estimated cost: ~1h 10m GPU for training, ~500 GPU-hours to re-screen.

### Not recommended

Rebuilding the protein set to raise ProtGPS similarity. The metric fails
positive controls (median within-complex cosine 0.2689, four of ten
co-crystallised pairs below 0.1), so optimising against it would degrade a set
built from experimental evidence.

## 5. What has actually been run

To be explicit, since this document discusses work that has not been done:

| | |
|---|---|
| Analyses performed for this audit | Evidence tabulation, seed-to-seed and within-complex similarity, evidence-versus-score comparison — all read-only on existing files |
| Models trained | **None** |
| Datasets regenerated | **None** |
| Results recomputed | **None** |
| Original files modified | **None** |

Every number in these audit documents was read or computed from a file already
in the project. No result is reported that was not actually produced.

# Workflow guide — building a multi-target binding model

A step-by-step account of the pipeline as it was actually implemented, written
so it can be re-run for KDM1A or adapted to another protein set.

This describes what was done, including the parts that are untidy. It is not an
idealised pipeline.

**Contents**

1. [Overview](#1-overview)
2. [Inputs you must supply](#2-inputs-you-must-supply)
3. [Stage A — define the protein set](#3-stage-a--define-the-protein-set)
4. [Stage B — assemble ligand data](#4-stage-b--assemble-ligand-data)
5. [Stage C — build the training matrix](#5-stage-c--build-the-training-matrix)
6. [Stage D — handle missing negatives](#6-stage-d--handle-missing-negatives)
7. [Stage E — split](#7-stage-e--split)
8. [Stage F — train](#8-stage-f--train)
9. [Stage G — evaluate](#9-stage-g--evaluate)
10. [Stage H — screen at scale](#10-stage-h--screen-at-scale)
11. [Manual judgement versus automation](#11-manual-judgement-versus-automation)
12. [Adapting to a different protein](#12-adapting-to-a-different-protein)
13. [Reproducibility requirements](#13-reproducibility-requirements)

---

## 1. Overview

```
protein of interest
   ↓  interaction databases, evidence filtering          [Stage A]
protein set (here: 132)
   ↓  ChEMBL / BindingDB / PDB / PubChem                 [Stage B]
measured activities (here: 428,013)
   ↓  canonicalise, pivot long → wide                    [Stage C]
training matrix (here: 29,512 × 132)
   ↓  property-matched decoys for one-sided tasks        [Stage D]
   ↓  scaffold-grouped stratified split                  [Stage E]
   ↓  chemprop multi-task training                       [Stage F]
trained model
   ↓  locked test set, scored once                       [Stage G]
   ↓  chunked GPU inference over a large library         [Stage H]
ranked output
```

Stages A and D carry the judgement calls. B, C, E–H are mechanical once their
parameters are fixed.

## 2. Inputs you must supply

| Input | Form | Notes |
|---|---|---|
| Seed protein | Gene symbol + UniProt accession | KDM1A / O60341 here |
| Additional seeds | List of symbols | 12 used here (the core complex) |
| Interaction sources | Database choice | BioGRID, IntAct, OpenCell, Complex Portal, a BioID dataset |
| Evidence criteria | Explicit rules | See Stage A; write them down before filtering |
| Activity threshold | Value + unit | Defines binder vs non-binder |
| Screening library | SMILES file | Optional; Stage H only |

Fix the evidence criteria **before** looking at results. Deciding them
afterwards turns a filter into a post-hoc rationalisation.

## 3. Stage A — define the protein set

Scripts: `scripts/00_protein_set/`, `scripts/01_biogrid/`

### A1. Pull interaction records

`01_biogrid_extract.py` queries the BioGRID REST API for the seed's
interactors. Secondary candidates — partners of partners — come from
`10_build_secondary_sphere_worklist.py` across five sources:

| Source | Candidate pairs collected here |
|---|---|
| IntAct | 7,273 |
| BioGRID | 5,366 |
| OpenCell | 1,293 |
| Barnes 2022 BioID | 302 |
| Complex Portal | 21 |

813 candidates entered the pipeline after deduplication.

### A2. Record the evidence type per interaction — the step that matters most

For every candidate, capture **what kind of evidence** supports it, not just
that evidence exists. The pipeline records:

| Flag | Meaning | What it supports |
|---|---|---|
| `Has_Direct_Complex_Evidence` | co-crystal, reconstituted complex, co-purification | direct physical interaction |
| `Has_APMS_Evidence` | affinity purification MS | co-complex membership |
| `Has_Proximity_Labeling_Evidence` | BioID and similar | spatial proximity in cells |
| `Has_CrossLinkingMS_Evidence` | XL-MS | direct contact, distance-constrained |
| `N_Distinct_Publications` | independent reports | reproducibility |

These are **not interchangeable**. Proximity labelling places two proteins
within a labelling radius; it does not show they bind. AP-MS shows co-complex
membership, not a direct interface. Conflating them inflates apparent
confidence.

In the KDM1A set: 85 proteins rest on proximity labelling, 49 on AP-MS, 12 on
direct/complex evidence, 0 on cross-linking MS. That makes it a
spatial/co-complex neighbourhood, and the documentation says so.

### A3. Filter on evidence quality

Applied here, in order:

1. UniProt localisation cross-check.
2. **Drop proteins supported only by overexpression experiments** — the
   interaction may be an artefact of non-physiological abundance.
3. Full-text screening of supporting literature
   (`08_fulltext_expression_filter.py`, `01b_pubmed_evidence_search.py`).

This produced the high-confidence pool carried forward to ligand-data
collection. Record the protein count at this step.

### A5. Apply the data-availability rule

A protein with no measured binder has no positive class and cannot be a task.
Here the rule is **≥ 1 measured binder**, which took 238 candidates to the
final 132. Stricter thresholds were compared (≥10 binders and ≥10 non-binders
retains 29) and not adopted.

Record the count at every stage as you go.

### A4. Optional — compartment scoring, and how to validate it

ProtGPS (Datar et al. 2025) scores sequence-based compartment propensity
across 12 compartments. Run via `setup_protgps_env.sh` →
`check_protgps_env.sh` → `build_813_sequences.py` →
`submit_protgps_inference.sh`. 691 of 813 matched the ProtGPS proteome.

**Validate any similarity metric against known positives before using it as a
filter.** `validate_proximity_metric.py` does this: it scores members of a
complex with structural evidence against each other.

On this project it failed. Members of the LSD1–CoREST–HDAC complex, which
appear together in deposited structures, had a median pairwise cosine of
0.2689, with four of ten pairs below 0.1 — HMG20B against RCOR1 scored 0.0001.
The score was also independent of experimental evidence strength.

The metric was therefore recorded as an exploratory annotation and **not used
to filter**. See `protein-selection-assessment.md`.

The general lesson: a similarity score that cannot recover known positives
cannot adjudicate unknowns. Test it before trusting it, and keep the test in
the repository.

### A6. Classify

Primary (direct seed interactor), Secondary (one hop), Seed. Classification
should follow the evidence flags from A2. Audit it — one protein here
(CDKN1A) sits in Primary with none of the four evidence flags set.

## 4. Stage B — assemble ligand data

Scripts: `scripts/02_ligand_data/`

Three sources, pulled separately and merged:

| Source | Scripts |
|---|---|
| ChEMBL | `ligand_matrix_step1_chembl_local.py`, `kdm1a_step5/6_*` |
| BindingDB | `ligand_matrix_step2_bindingdb_local.py` + `step2b`/`step2c` recovery |
| PDB / PubChem | `kdm1a_step3/4_*` |

Then `ligand_matrix_step3_merge_classify_export_local.py`, and a gap-fill pass
for sparse targets.

**Expect API failures.** BindingDB refused some targets intermittently; those
were re-fetched by curl and imported from JSON. Build the recovery path in
rather than bolting it on.

**Record access dates.** This implementation did not, so a re-pull cannot be
distinguished from database growth. Set `CONTACT_EMAIL` in the environment —
PDB and PubChem ask for it in the User-Agent.

## 5. Stage C — build the training matrix

Script: `step1_build_multitask_dataset.py`

Long (one row per protein–molecule pair) to wide (one row per molecule, one
column per protein).

**Canonicalise every SMILES with RDKit before pivoting.** The same molecule
written two ways pivots into two rows, silently, with no error. The script
reports how many rows canonicalisation merged.

Cells are `1`, `0`, or blank. **Blank means never tested** — chemprop
loss-masks it, so sparse coverage is handled natively and no molecule needs
testing against every protein.

What this build produced:

| | |
|---|---|
| Raw rows | 428,013 |
| Unparseable SMILES dropped | 7 |
| Molecules dropped, bad scaffold | 39 |
| Binder/non-binder conflicts dropped | 0 |
| Pairs kept | 427,952 |
| Unique molecules | 293,346 |
| Final matrix | 29,512 × 132, 99% empty |

Check the conflict count explicitly. Zero is a result worth reporting; a large
number means the activity threshold needs revisiting.

## 6. Stage D — handle missing negatives

Script: `scripts/03_training/kdm1a132_step0b_decoy_generation.py`

67 of 132 proteins had no measured non-binder anywhere. A classifier cannot
learn from positives alone.

DUD-E style property matching: for each real binder, draw decoys that are
**similar in bulk properties** so the model cannot learn "big versus small"
instead of chemistry, but **structurally dissimilar** so a decoy is unlikely to
be an unrecognised binder.

| Parameter | Value |
|---|---|
| Decoys per binder | 10 |
| Max Tanimoto to the binder | 0.40 |
| MW / cLogP / HBD / HBA / RotB / aromatic rings | ±30, ±1.0, ±1, ±2, ±2, ±1 |
| Random seed | fixed |

**Check what was delivered, not what was requested.** This run produced 1,708
decoys over 1,203 unique structures covering **59 of the 67** target proteins.
Eight found no property-matched dissimilar candidate and received none; the
script reports `NO DECOYS FOUND` rather than relaxing the criteria. That is
correct behaviour, and it means eight heads have no negatives of any kind.

**Keep decoys in a separate file.** Never merge them silently into the real
matrix. Report any decoy-derived metric beside, never instead of, a real-data
metric.

## 7. Stage E — split

Script: `kdm1a132_step1c_scaffold_stratified_split.py`

Two requirements that conflict, satisfied together:

**Grouping.** Every ligand gets a Bemis–Murcko scaffold. A whole scaffold group
goes to train, validation or test — never split. Without this a model memorises
a scaffold in training and appears to generalise when it is recognising a
near-twin.

**Stratification.** Groups are assigned by iterative stratification (Sechidis
et al. 2011) adapted to operate on groups: each group's label footprint is its
members' labels across all tasks. At each step the algorithm finds the (task,
class) combination hardest to satisfy and assigns the best-matching group to
whichever split most needs it. Target 70/15/15 by row count.

The objective is to maximise how many tasks end up with **both classes in
validation and test**, without breaking a scaffold.

Even so, 88 of 132 tasks here had a single class in the test split. Expect
this with sparse data, and report it.

> Earlier scripts `kdm1a132_step1_build_locked_split.py` and
> `build_locked_splits.py` predate this and would reintroduce leakage. They are
> kept only so the job history reads.

## 8. Stage F — train

Scripts: `kdm1a132_step2_run_all_strategies.py`, `kdm1a132_custom_losses.py`,
`kdm1a132_step3_evaluate_and_select.py`, `kdm1a132_step4_final_retrain_and_test.py`

chemprop v2 with CheMeleon pretrained message passing; one shared
representation, N output heads, each a binary classifier.

Multi-task rather than N separate models because most proteins have very
little data of their own — sharing a representation lets sparse tasks borrow
from dense ones.

**Compare imbalance strategies rather than assuming one.** Ten were run here:
`baseline`, `binary_mcc`, `oversampled_bce`, `oversampled_mcc`,
`task_weighted`, `custom_pos_weight`, `focal_loss`, `ensemble_baseline`,
`oversampled_weighted`, `task_weighted_mcc`. Selection on validation;
`8_ensemble_baseline` won.

Hyperparameters from a 24-task grid search: `d_h=500, depth=3, dropout=0.1,
aggregation=sum`.

**Expect it not to work first time.** Roughly twelve consecutive jobs failed
here on 6 August 2026 including an OOM; the successful restructure came five
days later. Budget for that.

**Fix the task order once.** `TASK_COLS` in
`kdm1a132_predict_inference.py` defines the output order, KDM1A last. Every
downstream script imports it. Reordering silently mislabels every probability
with no error raised.

## 9. Stage G — evaluate

Script: `kdm1a132_step4_final_retrain_and_test.py` — **run once.**

Scoring the reserved test set repeatedly while tuning turns it into a
validation set and the number stops meaning anything.

**Compute the PR-AUC no-skill baseline.** It equals positive-class prevalence,
unlike AUROC's fixed 0.5. `compute_prevalence_baseline.py` does this.
Without it, PR-AUC 0.95 on a 94%-positive task looks like a result and is not.

**Report evaluation power alongside performance.** Here: 44 of 132 tasks
scoreable, of which 14 had ≤2 compounds in one class and 6 landed exactly on
their floor. Only **15 tasks had ≥10 in both classes** — the interpretable
cohort, 11% of outputs. Macro PR-AUC over those: 0.9287 against a 0.6433 floor,
1.58× lift.

A macro average over tasks of wildly different sizes is dominated by the small
ones. Report the median, the size distribution, and a well-powered subset.

## 10. Stage H — screen at scale

Scripts: `scripts/04_screening/` (companion repository)

Three pieces: prep (verify, decompress, split into chunks), a dependency
launcher (`--dependency=afterok`, so nothing runs on a half-built dataset), and
a GPU array.

Patterns worth copying:

- **One chunk per array task**, bounded concurrency.
- **Skip if the output stats file exists**, so a resubmit never redoes finished
  work. Four tasks were held mid-run here and the array resumed correctly.
- **Write only survivors.** Keeping all predictions would have run to terabytes;
  filtering as you score gave 78 MB.
- **Write a per-chunk stats file.** Those are the only record of what the
  non-hits scored, and they are where the "24% of a random library clears the
  threshold" figure came from.

**Validate the filter's behaviour.** Here KDM1A ≥ 0.5 admitted ~24% of a random
library while the mean-across-132 criterion admitted ~10 per 2M. The second did
all the selecting; the first was a floor. Know which of your filters is active
before interpreting the output.

## 11. Manual judgement versus automation

| Step | Mode | Notes |
|---|---|---|
| Choosing seeds | **Judgement** | Determines everything downstream |
| Evidence criteria | **Judgement** | Fix before filtering |
| Overexpression-only exclusion | **Judgement** | Requires reading methods |
| Full-text literature screening | **Judgement** | Partly scripted, needs review |
| Primary/Secondary classification | **Judgement**, auditable | Should follow evidence flags |
| Interaction pull | Automated | — |
| Compartment scoring | Automated | **Validate before using** |
| Activity data retrieval | Automated | Expect API failures |
| Canonicalisation, pivot | Automated | — |
| Decoy generation | Automated, parameters are judgement | Check coverage delivered |
| Split | Automated | — |
| Strategy comparison | Automated | — |
| Final model selection | Automated on validation | — |
| Test scoring | Automated, **once** | — |
| Interpreting metrics | **Judgement** | Baselines and power matter |

Anything marked judgement must be written down when the decision is made.
Several gaps in this project exist because a decision was made and not
recorded.

## 12. Adapting to a different protein

Project-specific values to change:

| Variable | Here | Where |
|---|---|---|
| Seed protein | KDM1A / O60341 | `01_biogrid_extract.py` |
| Additional seeds | 12 complex members | `00_protein_set/` |
| Protein set size | 132 | flows from Stage A |
| `TASK_COLS` | 132 symbols, KDM1A last | `kdm1a132_predict_inference.py` |
| Allocation / paths | `st-hkilgo01-1` | SLURM headers |
| Screening library | Enamine REAL 1.6B | `04_screening/` |

Reusable without change: the long→wide builder, decoy generation, the
scaffold-grouped split, strategy comparison, the chunked screening pattern,
`compute_prevalence_baseline.py`, `validate_proximity_metric.py`.

Scales with protein count: output dimension, decoy volume, split difficulty.
Sparser sets give more one-sided tasks and less evaluable model.

## 13. Reproducibility requirements

**Record as you go:**

- Database access dates.
- Every judgement call, at the time it is made.
- Parameters actually used, not intended.
- Delivered output alongside requested output — decoy generation here asked
  for 10 per binder and delivered 1,708 across 59 of 67 proteins.

**Protect:**

- The trained checkpoint — copy off purgeable scratch immediately. It is 108 MB
  and nothing downstream can be reproduced without it.
- The reserved test set — score once.
- Original result files — never overwrite; version in parallel.

**Pin:**

- All dependency versions from the environment that produced the results
  (`pip freeze`), not from memory.
- Random seeds wherever a script has one; record where it does not.

**Verify before publishing:**

- Every number traces to a file.
- Documented parameters match the source.
- Scripts named in documents exist; scripts present are documented.
- Confirm each source file belongs to this project — check its identifiers
  intersect your protein set before using it.

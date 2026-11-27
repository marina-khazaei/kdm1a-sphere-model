# Stage 0 — How the 132-protein sphere was built

This is the part of the pipeline that is hardest to reproduce and most important
to document, because every number downstream depends on which proteins are in
the set.

---

## The question

KDM1A does not act alone. It sits in a protein neighbourhood, and the goal was
to define that neighbourhood in a way that is defensible — not simply "everything
that has ever been reported to touch KDM1A", which would be large, noisy, and
dominated by overexpression artefacts.

Two filters were applied in sequence: **does it interact**, then **does it live
in the same place**.

---

## Step 0.1 — Interaction candidates

Source: BioGRID KDM1A interaction records. **813 records** entered the pipeline.

Secondary-sphere candidates (proteins that interact with a KDM1A partner rather
than with KDM1A itself) were pulled from five sources and merged:

| Source | Candidate pairs |
|---|---|
| IntAct | 7,273 |
| BioGRID | 5,366 |
| OpenCell | 1,293 |
| Barnes 2022 BioID | 302 |
| Complex Portal | 21 |
| **total (pre-dedup)** | **14,255** |

Scripts: `scripts/00_protein_set/10_build_secondary_sphere_worklist.py`,
`11_build_unresolved_pipeline_queue.py`.

---

## Step 0.2 — Compartment scoring with ProtGPS

The 813 proteins were scored for subcellular compartment membership using
[ProtGPS](https://github.com/) (Datar et al. 2025, *Cell*), run on Sockeye.

Working directory: `/scratch/st-hkilgo01-1/marinakhazaei/protgps/` — a clone of
the ProtGPS repository with the inputs added.

| File | Role |
|---|---|
| `build_813_sequences.py` | assembles the 813 sequences for inference |
| `KDM1A_813_sequences_for_protgps.csv` | the input (734 KB) |
| `KDM1A_813_unresolved.csv` | the few that could not be resolved to a sequence |
| `run_protgps_inference.py` | runs the model |
| `submit_protgps_inference.sh` | SLURM wrapper |
| `setup_protgps_env.sh`, `check_protgps_env.sh` | environment setup |
| `KDM1A_compartment_master_table.csv` | **output** — 12 compartment scores per protein |

Of the 813, **691** matched the ProtGPS proteome and received scores.

The 12 compartments scored: nuclear speckle, P-body, PML body, post-synaptic
density, stress granule, chromosome, nucleolus, nuclear pore complex, Cajal
body, RNA granule, cell junction, transcriptional.

---

## Step 0.3 — Comparison against the seed, and a decision worth recording

Each candidate's 12-dimensional compartment profile was compared against **12
seed proteins individually**, not against an average of them.

This matters. An averaged "KDM1A signature" was considered and rejected, because
the 12 seeds span **six different top compartments** — an average of six
different profiles represents none of them and would have scored candidates
against a fiction. Comparison was therefore made seed by seed, using cosine,
Pearson and Spearman similarity plus Euclidean distance, all of which are
columns in the master table.

This is the single most consequential methodological choice in Stage 0.

---

## Step 0.4 — Evidence filtering

Candidates were filtered on the quality of the evidence behind the interaction,
not just its existence:

- UniProt cross-check of localisation
- removal of proteins supported **only** by overexpression experiments, where
  the interaction may be an artefact of non-physiological abundance
- full-text screening of the supporting literature
  (`08_fulltext_expression_filter.py`, `01b_pubmed_evidence_search.py`)

This produced the high-confidence candidate pool that was carried into
ligand-data collection. **The count at this intermediate stage is not
recorded in any surviving file.**

---

## Step 0.5 — The final set

The sphere used by the model is **132 proteins**:

| Tier | Count |
|---|---|
| Primary (direct KDM1A interactors) | 51 |
| Secondary (one hop out) | 80 |
| Seed (KDM1A itself) | 1 |
| **total** | **132** |

File: `results/KDM1A_132proteins_with_sphere_tier.csv`
(columns: `Protein_gene`, `N_binders`, `N_nonbinders`, `Sphere_Tier`)

On Sockeye: `kdm1a132_protein_tier.csv` (133 lines = 132 + header) in both
`kdm1a132_scafstrat_decoy_12580224/` and
`kdm1a132_compartment/sockeye_full_rerun_v2/`.

---

## Two discrepancies, resolved and unresolved

### "194 vs 132" — resolved

An earlier deck showed 194 proteins on one slide and 132 on another, and this
sat unresolved for some time.

A search across both Sockeye trees for any protein list, target-column list or
tier file found **no file with 194 rows**. The protein-list files are 133 lines
(132 + header) and 1,165 lines (the separate outside-sphere set). 194 therefore
never existed as a data artefact.

**132 is the protein count.** The 194 on the earlier slide refers to something
else — an intermediate stage or a different quantity — and should not be cited
as a protein count.

## The selection rule — found and verified, 27 November 2026

**A protein enters the final set if it has at least one measured binder in the
v4 ligand matrix.**

Verified by exact set equality:

```
{ proteins in kdm1a_v4_full_binder_summary.csv with N_binders >= 1 }
      ==  { the 132 proteins in KDM1A_132proteins_with_sphere_tier.csv }
                                                                  -> True
```

All 132 appear in the v4 summary with **identical** binder and non-binder
counts (132 of 132 match exactly). No protein in the tier file is absent from
the v4 summary.

### The funnel

| Stage | Count | Source |
|---|---|---|
| Interaction candidates scored by ProtGPS | 813 | `KDM1A_compartment_master_table.csv` |
| Proteins carried into the v4 ligand matrix | 238 | `kdm1a_v4_full_binder_summary.csv` |
| **With ≥ 1 measured binder — the final set** | **132** | `KDM1A_132proteins_with_sphere_tier.csv` |
| Dropped: zero measured binders | 106 | 11 of these had non-binder data only |

228 of the 238 are among the 813 candidates.

### Why ≥ 1 and not something stricter

A protein with no measured binder cannot be a task in a binding classifier —
there is no positive class to learn. The threshold is the minimum that makes a
task well-posed.

Stricter thresholds were explored and not adopted.
`kdm1a_filter_support_threshold_colab.py` implements **≥ 10 binders AND ≥ 10
non-binders**, which on the same data retains only **29** proteins;
`KDM1A_support_threshold_comparison.xlsx` records the comparison. On this
data the thresholds give:

| Rule | Proteins retained |
|---|---|
| ≥ 1 binder (**adopted**) | **132** |
| ≥ 2 binders | 91 |
| ≥ 3 binders | 71 |
| ≥ 5 binders | 48 |
| ≥ 10 binders | 37 |
| ≥ 10 binders and ≥ 10 non-binders | 29 |

The permissive threshold maximises neighbourhood coverage at the cost of
per-task reliability, and that trade-off is visible downstream: 67 of the 132
have no measured negatives, 88 task heads could not be evaluated, and only 15
are well-powered. See `05-evaluation.md`.

### What this means for the protein set

The 132 is **KDM1A-associated proteins that have at least one measured
ligand** — an intersection of biological association with data availability.
It is not a ranking of association strength, and it should not be described as
one. The excluded candidates are on average better evidenced: 46% High
confidence against 23%, and 264 with direct or complex-level evidence against
12. They were excluded for lacking ligand data, not for weak evidence.

This also explains why seven of the twelve seed proteins are absent — GFI1,
GFI1B, HMG20A, HMG20B, PHF21A, RCOR2 and ZMYM2. HMG20B, PHF21A and ZMYM2 are
core CoREST subunits with structural evidence, but without measured ligands
they cannot be model tasks.

### Correction history

This section was wrong twice before. An earlier draft asserted the
ligand-availability rule without testing it; a later draft retracted the
assertion after a test against `multitask_target_columns.txt` appeared to
refute it. **That test was invalid** — the file belongs to a different,
broader build that contains neither KDM1A nor HDAC1. The correct source is
`kdm1a_v4_full_binder_summary.csv`, and against it the rule reproduces the
132 exactly.

### The CNOT12 discrepancy — located precisely, 26 November 2026

This has been corrected twice. The verified position, from direct set
comparison of all four files:

| Comparison | Result |
|---|---|
| Tier file vs training matrix | **identical** |
| Tier file vs screening output | **identical** |
| Training matrix vs screening output | **identical** |
| Tier file vs **conservation results** | differ by one: see below |

| Protein | Tier file | Training matrix | Screening output | Conservation |
|---|---|---|---|---|
| TNKS1BP1 | yes | yes | yes | **no** |
| CNOT12 | no | no | no | **yes** |

**The modelling pipeline is internally consistent.** The tier file, the
training matrix and the screening output contain exactly the same 132
proteins.

**The conservation analysis was run on a list with one substitution.** It
covers CNOT12, which is not in the model, and omits TNKS1BP1, which is. Both
files hold 132 rows, which is why the difference went unnoticed.

Consequences: there is no conservation result for TNKS1BP1, and the CNOT12
conservation row describes a protein the model does not score. Neither affects
any model output. To close it, re-run the conservation step on the tier-file
list.

An earlier version of this document attributed the difference to the training
matrix, and a first correction then stated the discrepancy did not exist at
all. Both were wrong. The difference is real and sits between the conservation
results and the model.

---

## What is still missing from this document

- the protein count at the evidence-filtering stage (the final rule is verified: ≥1 measured binder)
- the similarity cutoff used in Step 0.3, and whether it was applied per-seed or
  as an any-seed rule
- the four clusters mentioned in earlier notes: how they were formed and whether
  cluster membership filtered anything

These need either Marina's notes or a read of the scripts in
`kdm1a132_compartment/`. They are listed in `docs/open-questions.md` so they are
not silently forgotten.

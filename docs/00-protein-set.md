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

This produced **120 high-confidence proteins**.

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

### 120 → 132 — investigated 26 November 2026, and partly answered

The twelve-protein gap between the "120 high-confidence" set and the final 132
could not be reconstructed as a documented rule. Nine candidate filters were
tested against the master table; none leaves a remainder of twelve:

| Candidate rule | Members of the 132 passing | Remainder |
|---|---|---|
| ≥2 distinct publications | 27 | 104 |
| ≥2 interaction records | 30 | 101 |
| High evidence confidence | 30 | 101 |
| Direct or AP-MS evidence | 54 | 77 |
| Proximity labelling | 86 | 45 |
| `is_core_partner` | 24 | 107 |
| No manual-review flag | 102 | 29 |
| ≥2 publications or direct | 30 | 101 |
| ≥2 records or direct | 31 | 100 |

**The rule, if it was a single rule, is not recoverable from the files.**

### What the test did establish

Comparing the 132 against the 682 candidates that were excluded shows the set
was **not** selected on evidence strength:

| | In the 132 | Excluded |
|---|---|---|
| High evidence confidence | 30 (23%) | **313 (46%)** |
| Direct / complex evidence | 12 | **264** |
| `is_core_partner` | 24 | **172** |
| ≥2 distinct publications | 27 (21%) | 92 (13%) |
| Median publications | 1 | 1 |

**92 excluded proteins have more published support than most of the included
ones, and 264 excluded proteins have direct or complex-level evidence against
12 included.** If the selection had maximised evidence quality, the set would
look very different.

Every one of the 132 does have ligand data — all have at least one measured
binder, median 3 — and a protein with none cannot become a task in a binding
model. That makes ligand availability a **necessary** condition for inclusion.

**It is not established as the selecting rule.** A test of that hypothesis on
27 November 2026 was invalid: it compared the candidate list against
`multitask_target_columns.txt`, which describes a different, broader build
containing neither KDM1A nor HDAC1. The test proved nothing, and the
conclusion drawn from it is withdrawn.

**The honest position: why the other 682 candidates were excluded cannot be
recovered from the files in this project.** What is established is only what
they were *not* selected on — evidence strength, since the excluded group is
substantially better evidenced.

Recovering the actual rule needs either a record of the decision or the
intermediate files from that stage.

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

- the exact rule that took 120 → 132
- the similarity cutoff used in Step 0.3, and whether it was applied per-seed or
  as an any-seed rule
- the four clusters mentioned in earlier notes: how they were formed and whether
  cluster membership filtered anything

These need either Marina's notes or a read of the scripts in
`kdm1a132_compartment/`. They are listed in `docs/open-questions.md` so they are
not silently forgotten.

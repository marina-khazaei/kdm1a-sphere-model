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

### 120 → 132 — unresolved

Twelve proteins appear between the 120 high-confidence set and the final 132.
The step that added them is not documented here and should be, since it is the
last undocumented link in the chain.

### 131 vs 132 — explained

The conservation analysis covers 132 proteins; the ligand analysis covers 131.
The difference is **CNOT12**, which is in the sphere tier file but has no column
in the training matrix. Both numbers are correct — they refer to different
files. State which one is meant whenever either is quoted.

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

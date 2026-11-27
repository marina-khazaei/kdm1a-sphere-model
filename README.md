# kdm1a-sphere-model

## Scope

The model predicts, for a given molecule, a binding probability against each of
132 proteins associated with KDM1A. The set was derived from interaction
evidence in BioGRID and related databases, then restricted to proteins with at
least one measured ligand — see `docs/00-protein-set.md` for the derivation
and `docs/protein-evidence-audit.md` for a per-protein evidence audit.

The set comprises 50 Primary (direct KDM1A interactors), 81 Secondary (one hop
out) and KDM1A itself. Evidence rests mainly on proximity labelling (85
proteins) and AP-MS (49); 12 have direct or complex-level evidence. Median
evidence depth is one distinct publication per protein, which is the set's main
limitation.

This repository covers building and evaluating the model. It does not make or
test biological claims about why these proteins co-occur.

## Methodology

**1 · Assemble candidates.** KDM1A interactors from BioGRID, IntAct, OpenCell,
a BioID dataset and Complex Portal. Score every candidate for compartment
localisation with ProtGPS, then filter on evidence quality — UniProt
cross-check, removal of overexpression-only support, full-text screening.
→ `docs/00-protein-set.md`, `docs/01-biogrid-extraction.md`, `docs/02-protgps-compartments.md`

**2 · Apply the selection rule.** Surviving candidates are carried into the v4
ligand matrix, and the final set is those with **at least one measured
binder**. A protein with no measured binder has no positive class and cannot
be a task in a binding classifier.

```
813 candidates  →  691 ProtGPS-matched  →  238 in the v4 ligand matrix
                →  132 with ≥1 measured binder
```

Verified by exact set equality against
`results/kdm1a_v4_full_binder_summary.csv`; re-derive with
`scripts/00_protein_set/verify_selection_rule.py`. Result: 50 Primary, 81
Secondary, KDM1A as seed.

Stricter thresholds were explored and not adopted — ≥10 binders and ≥10
non-binders retains only 29 proteins
(`scripts/00_protein_set/kdm1a_filter_support_threshold_colab.py`).

**3 · Collect binding measurements.** ChEMBL, BindingDB, PDB and PubChem for
all 132 targets.
→ `docs/data-sources.md`

**4 · Build the training matrix.** Canonicalise every SMILES with RDKit *before*
pivoting, then reshape long → wide: one row per molecule, one column per
protein. Result is **29,512 molecules × 132 proteins**, with 28,572 ones,
10,797 zeros and 3,856,215 blanks. Blank means never tested, and chemprop
loss-masks it.
→ `docs/03-ligand-data.md`

**5 · Generate decoys where there are no negatives.** 67 proteins have no
measured non-binder anywhere. Property-matched DUD-E-style decoys were
generated for them, kept in a separate file, and never merged into the real
matrix.
→ `docs/03-ligand-data.md`

**6 · Split without leaking.** Bemis–Murcko scaffold groups are atomic — a
whole group goes to train, validation or test, never split — and groups are
then assigned by iterative stratification across all 132 label columns,
70/15/15.
→ `docs/04-training.md`

**7 · Train and select.** chemprop v2 with CheMeleon pretrained message
passing, 132 output heads. Several class-imbalance strategies were compared,
one selected on validation, then retrained. Final model: SLURM job
**12580224**, checkpoint `epoch=5-step=1938.ckpt`.
→ `docs/04-training.md`

**8 · Evaluate once.** Locked test set, scored a single time. Macro
**PR-AUC 0.7597** across the 44 of 132 tasks that had both classes present —
but that average weights a 2-compound task the same as a 1,647-compound one.
On the 15 tasks with at least ten compounds in *both* classes — the ones where
the metric means anything — PR-AUC is **0.9287 against a no-skill floor of
0.6433, a 1.58× lift**. No task anywhere scored below its own floor.
**KDM1A: PR-AUC 0.9876, AUROC 0.9491, on 922 test compounds.**
→ `docs/05-evaluation.md`

```mermaid
flowchart TD
    A[BioGRID + IntAct + OpenCell<br/>BioID + Complex Portal] --> B[813 candidates]
    B --> C[ProtGPS compartment scoring]
    C --> D[691 matched]
    D --> E[Evidence filtering<br/>drop overexpression-only<br/>UniProt cross-check<br/>full-text screen]
    E --> F[238 carried into<br/>the v4 ligand matrix]
    F --> G{"N_binders >= 1 ?"}
    G -->|yes, 132| H[FINAL SET<br/>132 proteins]
    G -->|no, 106| I[dropped:<br/>no measured binder]
    H --> J[ChEMBL + BindingDB + PDB]
    J --> K[29,512 x 132 matrix<br/>28,572 pos / 10,797 neg]
    K --> L[Decoys for 67<br/>zero-negative proteins]
    L --> M[Scaffold-grouped<br/>stratified split 70/15/15]
    M --> N[chemprop v2 + CheMeleon<br/>132 heads]
    N --> O[Final model<br/>job 12580224]
    O --> P[Test: KDM1A AUROC 0.9491<br/>macro PR-AUC 0.7597 over 44 tasks]
```

The selection rule at **G** is verified by exact set equality against
`results/kdm1a_v4_full_binder_summary.csv`; re-derive it with
`scripts/00_protein_set/verify_selection_rule.py`.


## Using the files

### Score your own compounds

```bash
conda env create -f environment.yml
conda activate kdm1a-sphere
```

`scripts/04_inference/kdm1a132_predict_inference.py` is the entry point. It
needs the trained checkpoint, which is not in this repository (too large, and
it is the project's main asset):

```
/arc/project/st-hkilgo01-1/mkhaza01/checkpoints/epoch=5-step=1938.ckpt
```

Input is a file of SMILES. Output is one row per molecule with 132 probability
columns.

**Import `TASK_COLS` from that script; never retype the list.** It fixes the
order of the 132 output heads, with KDM1A last. Reordering it mislabels every
probability in every downstream file and raises no error.

### Key data files

| File | What it is |
|---|---|
| `KDM1A_132proteins_training_matrix.csv` | 29,512 × 137 (5 metadata + 132 proteins). KDM1A is column 137 |
| `KDM1A_132proteins_with_sphere_tier.csv` | The 132 proteins with binder counts and Primary/Secondary/Seed tier |
| `kdm1a132_decoy_labels.csv` | 1,708 synthetic negatives, kept separate from real data |
| `kdm1a132_TEST_SET_RESERVED_scafstrat_DO_NOT_TOUCH.csv` | 4,443 rows. Scored once. Leave it alone |
| `multitask_build_summary.csv` | QC counts for the matrix build |

The KDM1A column on its own (5,209 binders, 944 non-binders) is a ready-made
labelled benchmark set for any method needing KDM1A actives.

### Rebuilding from scratch

`docs/reproduce.md` has the ordered steps with runtimes and which need a GPU.

## Repository layout

```
docs/      methodology stage by stage, provenance, limitations
scripts/
  00_protein_set/   BioGRID → ProtGPS → 132
  01_biogrid/       interactor extraction
  02_ligand_data/   fetch, merge, build the matrix
  03_training/      decoys, split, strategy comparison, final retrain
  04_inference/     scoring new compounds; defines TASK_COLS
```

## Documentation

| | |
|---|---|
| [`docs/00-protein-set.md`](docs/00-protein-set.md) | How 813 candidates became 132 |
| [`docs/01-biogrid-extraction.md`](docs/01-biogrid-extraction.md) | API parameters, evidence tiers |
| [`docs/02-protgps-compartments.md`](docs/02-protgps-compartments.md) | Compartment scoring |
| [`docs/03-ligand-data.md`](docs/03-ligand-data.md) | Sources, matrix construction, decoys |
| [`docs/04-training.md`](docs/04-training.md) | Split design, strategies, the checkpoint |
| [`docs/05-evaluation.md`](docs/05-evaluation.md) | Test metrics and what they mean |
| [`docs/06-inference.md`](docs/06-inference.md) | Scoring new compounds in detail |
| [`docs/data-sources.md`](docs/data-sources.md) | Databases, versions, access |
| [`docs/reproduce.md`](docs/reproduce.md) | Step-by-step rebuild |
| [`docs/protein-selection-assessment.md`](docs/protein-selection-assessment.md) | Why proximity scores do not invalidate the protein set |
| [`docs/protein-evidence-audit.md`](docs/protein-evidence-audit.md) | Per-protein evidence, inconsistencies, disposition |
| [`docs/protein-list-revision.md`](docs/protein-list-revision.md) | Original versus proposed list |
| [`docs/model-revision-plan.md`](docs/model-revision-plan.md) | Implications and versioned retraining plan |
| [`docs/audit-report.md`](docs/audit-report.md) | Independent audit: 14 errors found, root causes, impact analysis |
| [`docs/data-provenance.md`](docs/data-provenance.md) | Which dataset underpins which analysis, and which files belong to other projects |
| [`docs/review-flags.md`](docs/review-flags.md) | The 25 unresolved curation flags: what evidence they have, why a literature read is needed |
| [`docs/verification-report.md`](docs/verification-report.md) | Every figure re-derived from source; 45 checked, 0 mismatches |
| [`docs/literature-evidence.md`](docs/literature-evidence.md) | Curated PMID-backed evidence, and what proximity labelling does and does not show |
| [`docs/workflow-guide.md`](docs/workflow-guide.md) | The implemented pipeline, end to end |
| [`docs/validation-plan.md`](docs/validation-plan.md) | What is unvalidated, what closes each gap, and the cost |
| [`docs/script-index.md`](docs/script-index.md) | Every script, what it does, which are superseded |
| [`docs/provenance.md`](docs/provenance.md) | Which SLURM job produced what |
| [`docs/limitations.md`](docs/limitations.md) | Where the model is weak |
| [`docs/open-questions.md`](docs/open-questions.md) | Unresolved items |

## Limitations in brief

67 of 132 proteins have no real negatives, so their heads learn from decoys and
cannot be validated against measurements. The label matrix is 99% empty. Only
44 of 132 tasks were scoreable on the test set, so **the model is unvalidated
on most of its outputs** — a high probability from one of the other 88 heads
has no measured accuracy behind it. Full detail in `docs/limitations.md`.

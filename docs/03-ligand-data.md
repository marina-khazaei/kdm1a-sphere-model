# Stage 3 — Ligand data and the training matrix

Turning "132 proteins of interest" into something a model can learn from:
compounds with measured activity against those proteins, in the shape chemprop
expects.

Scripts: `scripts/02_ligand_data/`

---

## Where the measurements come from

Three public sources, pulled separately and merged:

| Source | Scripts |
|---|---|
| ChEMBL | `ligand_matrix_step1_chembl_local.py`, `kdm1a_step5_chembl_functional_fetch_local.py`, `kdm1a_step6_merge_chembl_functional_v4_local.py` |
| BindingDB | `ligand_matrix_step2_bindingdb_local.py`, plus `step2b_manual` and `step2c_curl_json_import` for targets the API refused |
| PDB / PubChem | `kdm1a_step3_pdb_pubchem_fetch_local.py`, `kdm1a_step4_merge_pdb_pubchem_v3_local.py` |

Merging and classification: `ligand_matrix_step3_merge_classify_export_local.py`.
A later gap-filling pass (`kdm1a_gapfill_step1_fetch_local.py`,
`kdm1a_gapfill_step2_merge_into_v2_local.py`) went back for targets that came
out sparse.

The BindingDB retry scripts exist because the API intermittently failed on some
targets — those were re-fetched by hand via curl and imported from JSON. Worth
knowing if the pull is ever repeated.

---

## Long to wide

`step1_build_multitask_dataset.py` does the reshape.

The raw merged file is **long** format — one row per protein–molecule pair,
**428,013 rows across 1,721 UniProt targets and 293,346 unique molecules**.
Chemprop's multi-task mode needs **wide** format: one row per molecule, one
column per protein, each cell 0, 1, or blank.

Blank means "never tested". Chemprop loss-masks blank cells during training, so
sparse coverage is handled natively and every molecule does not need testing
against every protein. That is just as well — in the final 132-protein matrix,
**3,856,215 of the cells are empty** against 28,572 ones and 10,797 zeros.

### One detail that matters more than it looks

Every SMILES is canonicalised with RDKit **before** pivoting. The same molecule
can be written several ways, and pivoting on raw SMILES text would split one
real compound across two rows — quietly, with no error. The script reports how
many rows the canonicalisation merged.

Conflicts, where the same protein–molecule pair is reported both as binder and
non-binder, are dropped and counted in `multitask_build_summary.csv`.

---

## The final matrix

`KDM1A_132proteins_training_matrix.csv` — **29,512 compounds × 132 proteins**,
plus five metadata columns.

| Column | Contents |
|---|---|
| `Ligand_identity_key` | internal identifier |
| `Canonical_SMILES` | RDKit canonical SMILES |
| `ChEMBL_IDs`, `BindingDB_IDs` | source identifiers |
| `Sources` | which databases contributed |
| 132 gene-symbol columns | `1`, `0`, or `N/A` |

KDM1A is the **last** column, number 137. Its own data: **5,209 binders, 944
non-binders**. That column is a ready-made benchmark set for any method that
needs labelled KDM1A actives.

**Known defect:** 14 of the 29,512 rows have an empty `Canonical_SMILES`. They
carry a BindingDB identifier but no structure, so they are unusable and should
be dropped explicitly rather than silently.

---

## Decoys — read this before using any enrichment number

Script: `scripts/03_training/kdm1a132_step0b_decoy_generation.py`

**67 of the 132 proteins have zero real non-binder measurements anywhere** in
ChEMBL, BindingDB or the PDB. A classifier cannot learn from positives alone,
so synthetic negatives were generated for those proteins.

The method is DUD-E style property matching. For each real binder of a
zero-negative protein, decoys are drawn from the rest of the compound library
that are:

**similar in bulk physicochemical properties**, so the model cannot cheat by
learning "big versus small" instead of binding chemistry —

| property | tolerance |
|---|---|
| molecular weight | ± 30 |
| cLogP | ± 1.0 |
| H-bond donors | ± 1 |
| H-bond acceptors | ± 2 |
| rotatable bonds | ± 2 |
| aromatic rings | ± 1 |

**but structurally dissimilar**, Morgan fingerprint Tanimoto **below 0.40**, so
a decoy is unlikely to be an unrecognised real binder.

Ten decoys per binder requested, with a fixed random seed so the set is
reproducible.

### What the script asked for, and what it delivered

The script's parameters (`kdm1a132_step0b_decoy_generation.py`):
`N_DECOYS_PER_BINDER = 10`, `MAX_TANIMOTO_SIMILARITY = 0.40`, tolerances
`mw=30.0, logp=1.0, hbd=1, hba=2, rotb=2, aromatic_rings=1`, fixed seed.

What `kdm1a132_decoy_labels.csv` actually contains, recounted 26 November 2026:

| | |
|---|---|
| Decoy rows | 1,708 |
| Unique decoy structures | 1,203 |
| Proteins covered | **59** |
| Decoys per protein | 1 to 518 |
| Labels | all `0` |
| Method tag | `property_matched_decoy_DUDE_style` |

**59 of the 67 target proteins received decoys. Eight received none** — for
those, no compound in the library was both property-matched and sufficiently
dissimilar, and the script reports `NO DECOYS FOUND` rather than relaxing the
criteria. Those eight remain with no negatives of any kind, real or synthetic.

The wide 1-to-518 spread follows from ten-per-binder applied to proteins with
very different numbers of binders; it is not a per-protein cap.


### The two decisions worth defending

**Decoys live in their own file.** `kdm1a132_decoy_labels.csv` is never silently
merged into the real matrix. Any downstream use is run and reported as a
separate tier.

**And the script says so itself**, in its own header: *"a decoy is an
assumption, not a measurement... it can never be treated as equivalent to a
real assay result. Any model performance number computed against decoy labels
should always be reported next to, not instead of, the real-data number."*

That answers a question that had been open: **the decoys are property-matched
and can legitimately serve as a benchmark set**, provided results against them
are reported separately from results against real measurements.

---

## Related files

| File | Role |
|---|---|
| `kdm1a132_decoy_labels.csv` | one row per (protein, decoy SMILES) presumed-negative |
| `kdm1a132_decoy_provenance.csv` | which binder each decoy was matched to |
| `kdm1a132_protein_tier.csv` | 132 rows; tier values include `decoy_augmented` |
| `multitask_target_columns.txt` | the 1,721 UniProt columns of the pre-filter matrix |
| `multitask_build_summary.csv` | QC counts, including conflicts dropped |

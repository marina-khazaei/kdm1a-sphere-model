# Stage 3 — Ligand data and the training matrix

Assembles measured binding data for the 132 proteins and reshapes it into the
form chemprop expects.

Scripts: `scripts/02_ligand_data/`

## Rule

A protein–molecule pair is labelled `1` (binder), `0` (non-binder), or left
blank if never tested. **Every SMILES is canonicalised with RDKit before
pivoting**, so that one compound written two ways does not become two rows.
Blank cells are loss-masked during training, so sparse coverage is handled
natively.

## Sources

| Source | Scripts |
|---|---|
| ChEMBL | `ligand_matrix_step1_chembl_local.py`, `kdm1a_step5/6_*` |
| BindingDB | `ligand_matrix_step2_bindingdb_local.py`, with `step2b`/`step2c` for targets the API refused |
| PDB / PubChem | `kdm1a_step3/4_*` |
| Gap-fill pass | `kdm1a_gapfill_step1/2_*` |

Merge and reshape: `ligand_matrix_step3_merge_classify_export_local.py`,
then `step1_build_multitask_dataset.py`.

## The matrix

`KDM1A_132proteins_training_matrix.csv` — **29,512 compounds × 132 proteins**,
plus five metadata columns (137 total). KDM1A is the last column.

| | |
|---|---|
| Positives | 28,572 |
| Negatives | 10,797 |
| Blank (never tested) | 3,856,215 |
| KDM1A's own data | 5,209 binders / 944 non-binders |
| Rows with no structure | 14 |
| Proteins with no measured negative | 67 |

## Decoys

Script: `scripts/03_training/kdm1a132_step0b_decoy_generation.py`

**Rule:** for each real binder of a protein with no measured negatives, draw
decoys that are similar in bulk physicochemical properties but structurally
dissimilar, so the model cannot learn size instead of chemistry and a decoy
is unlikely to be an unrecognised binder.

| Parameter | Value |
|---|---|
| Decoys per binder requested | 10 |
| Max Tanimoto to the binder | 0.40 |
| MW / cLogP / HBD / HBA / RotB / aromatic rings | ±30, ±1.0, ±1, ±2, ±2, ±1 |
| Random seed | fixed |

Delivered: **1,708 decoys, 1,203 unique structures, covering 59 of the 67
target proteins.** Eight found no property-matched dissimilar candidate.

Decoys are written to their own file (`kdm1a132_decoy_labels.csv`) and never
merged into the real matrix. Any metric computed against them is reported as
a separate tier.

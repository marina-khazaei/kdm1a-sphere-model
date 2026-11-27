# Data provenance

Which file underpins which analysis.

## Rule

Before using a file, confirm its identifiers intersect the 132-protein set.
The working directory holds more than one research project, and filenames
alone do not identify which.

## Files used in this repository

| File | Shape | Used for |
|---|---|---|
| `KDM1A_compartment_master_table.csv` | 813 × 56 | Candidate list, compartment scores, evidence flags |
| `kdm1a_v4_full_binder_summary.csv` | 238 proteins | **The selection rule** — per-protein binder counts |
| `KDM1A_132proteins_sphere_tier_CURRENT.csv` | 132 × 4 | Final protein set and tiers |
| `KDM1A_132proteins_training_matrix.csv` | 29,512 × 137 | Model training data |
| `kdm1a132_decoy_labels.csv` | 1,708 rows | Synthetic negatives |
| `kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv` | 4,453 × 133 | Locked test set |
| `sphere_12580224_FINAL_TEST_RESULTS.json` | 132 per-task entries | Reported test metrics |
| `sphere_12580224_WINNER.json` | — | Strategy selection record |
| `kdm1a_model_metrics.csv` | 6 rows | Classical-ML single-target baselines |
| `biogrid_invitro_direct_candidates.csv` | 245 rows | Secondary interaction records |
| `KDM1A_module_literature_evidence.csv` | 19 publications | Curated literature evidence |

## Files in the working directory that belong to other projects

Do not use these here. All relate to an apoptosis / cell-death panel.

| File | Contains |
|---|---|
| `Evidence_Long_Format.csv` | RIPK1, PARP1, caspases — 27 targets, no overlap with the 132 |
| `Target_Mapping.csv` | Same panel, `Category = Apoptosis` |
| `multitask_target_columns.txt` | 1,721 targets from a different build; contains neither KDM1A nor HDAC1 |
| `target_column_support_counts.csv` | Per-target counts for that build |
| `multitask_build_summary.csv` | Summary of that build |
| `Cell_Death_Protein_Ligand_Matrix.xlsx`, `Binary_Matrix.csv`, `Potency_nM_Matrix.csv`, `Summary.csv`, `Conflicts.csv` | Same panel |

## Verified consistency

```
tier file  ==  training matrix columns  ==  screening output columns   (132)
tier file  ==  {v4 summary proteins with N_binders ≥ 1}                (132)
```

Re-derive with `scripts/00_protein_set/verify_selection_rule.py`.

# Data provenance

Which dataset underpins which analysis, and which files belong to other
projects. Produced during the audit of 26–27 November 2026 after unrelated
datasets were found in use.

---

## Datasets belonging to this project

| File | Shape | Used for | Verified |
|---|---|---|---|
| `KDM1A_compartment_master_table.csv` | 813 × 56 | Candidate list, ProtGPS compartment scores, interaction-evidence flags | Yes |
| `kdm1a_v4_full_binder_summary.csv` | **238** proteins | **The protein-selection rule.** Per-protein binder / non-binder counts from the v4 ligand matrix | Yes — reproduces the 132 exactly |
| `KDM1A_132proteins_with_sphere_tier.csv` | 132 × 4 | The final protein set and tiers | Yes |
| `KDM1A_132proteins_training_matrix.csv` | 29,512 × 137 | Model training data | Yes — all counts re-derived |
| `kdm1a132_decoy_labels.csv` | 1,708 rows | Synthetic negatives for zero-negative proteins | Yes |
| `kdm1a132_TEST_SET_RESERVED_DO_NOT_TOUCH.csv` *(Sockeye copy)* | 4,453 × 133 | The locked test set actually scored | Yes — task counts match the results file |
| `sphere_12580224_FINAL_TEST_RESULTS.json` | 132 per-task entries | Reported test metrics | Yes |
| `sphere_12580224_WINNER.json` | — | Strategy selection record | Yes |
| `conservation_results_132_ranked.csv` | 132 × 29 | Conservation analysis | Yes — but see substitution below |
| `KDM1A_module_literature_evidence.csv` | 20 rows, 19 PMIDs | Curated literature evidence | Yes |
| `KDM1A_spatial_neighbourhood_paper_evidence.csv` | 6 papers | Spatial-organisation literature | Yes |
| `KDM1A_final_evidence_categories_master.csv` | per gene | Curated evidence categories | Yes |
| `ALL_hits_808_chunks.csv` | 52,588 × 137 | Screening output, per-protein analysis | Yes |
| `fad_evidence/*.pdb` | 5 structures | FAD pocket measurement | Yes — re-run |
| `kdm1a_model_metrics.csv` | 6 rows | Classical-ML single-task baselines | Yes |

## Files that belong to OTHER projects — do not use here

Found during the audit. Each was either used in error or cited in error.

| File | Actually contains | Evidence | Status |
|---|---|---|---|
| `Evidence_Long_Format.csv` | **Cell-death / apoptosis dataset** — RIPK1, PARP1, DHODH, CASP1–10, MLKL. 54,773 rows, 27 targets | **Zero** overlap with the 132 | Never use for this project |
| `Target_Mapping.csv` | Same apoptosis panel, `Category = Apoptosis` | First rows CASP10, CASP9, CASP2 | Other project |
| `multitask_target_columns.txt` | 1,721 UniProt targets from a broader build | **Contains neither KDM1A nor HDAC1** | Not this project's target list |
| `target_column_support_counts.csv` | Per-target counts for that same 1,721 build | Totals match `multitask_build_summary.csv` to 3 rows | Not the final matrix |
| `multitask_build_summary.csv` | Summary of that broader intermediate build: 428,013 rows, 1,721 targets, 293,346 molecules | RBBP4 has 2 binders there against **676** in the final matrix | Upstream provenance only — not the matrix's composition |
| `Cell_Death_Protein_Ligand_Matrix.xlsx`, `Cell_Death_slide.pptx` | Cell-death project | Filename | Other project |
| `Binary_Matrix.csv`, `Potency_nM_Matrix.csv`, `Conflicts.csv`, `Summary.csv` | Same Aug-4 apoptosis batch as `Target_Mapping.csv` | Same timestamp and ID space | Other project — verify before any use |

**How they got in.** The project folder is flat and holds work from at least
two research streams. Generic filenames (`Summary.csv`, `Binary_Matrix.csv`,
`multitask_*`) do not say which stream they belong to, and the apoptosis files
share a naming convention with the KDM1A ones. The audit's rule is now: before
using a file, confirm its identifiers intersect the 132.

## Known substitution: conservation

`conservation_results_132_ranked.csv` holds 132 rows but **not the same 132**:
it contains **CNOT12** and omits **TNKS1BP1**. The tier file, training matrix
and screening output are identical to each other; only conservation differs.

Consequence: no conservation result exists for TNKS1BP1, and the CNOT12 row
describes a protein the model does not score. No model output is affected.

## Verified identical

Checked by direct set comparison:

```
tier file  ==  training matrix columns  ==  screening output columns     (132)
tier file  ==  {v4 summary proteins with N_binders >= 1}                 (132)
```

## Verification scripts

| Script | Checks |
|---|---|
| `scripts/00_protein_set/verify_selection_rule.py` | Re-derives the 132 from the v4 summary; set equality and per-protein counts |
| `scripts/00_protein_set/validate_proximity_metric.py` | Whether ProtGPS similarity recovers known complex members |
| `scripts/03_training/compute_prevalence_baseline.py` | PR-AUC no-skill baselines from the locked test set |

Each re-derives its numbers from source rather than reading them from
documentation.

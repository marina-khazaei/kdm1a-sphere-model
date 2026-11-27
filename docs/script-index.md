# Script index

Every script in this repository, what it does, and whether it is part of the
final workflow. The project accumulated variants over time; this says which
one is current.

Where a `_local` and a `_colab` variant both exist, **`_local` is the one that
produced the results here.**

## `scripts/00_protein_set/` — deriving the 132

| Script | Role | Status |
|---|---|---|
| `setup_protgps_env.sh` | Build the ProtGPS conda environment | Current |
| `check_protgps_env.sh` | Verify the environment before submitting | Current |
| `build_813_sequences.py` | Assemble FASTA for the 813 candidates | Current |
| `run_protgps_inference.py` | ProtGPS compartment scoring | Current |
| `submit_protgps_inference.sh` | SLURM wrapper for the above | Current |
| `kdm1a_filter_support_threshold_colab.py` | Support-threshold filter (>=10 binders AND >=10 non-binders). **Explored, not adopted** - retains 29; the set uses >=1 binder | Reference |
| `verify_selection_rule.py` | Independently re-derives the 132 from the v4 ligand summary | Current |
| `01b_pubmed_evidence_search.py` | Literature evidence for candidate proteins | Current |
| `03c_opencell_secondary_extract.py` | OpenCell localisation data for secondary-sphere candidates | Supporting |
| `05_barnes_bioid_extract.py` | BioID proximity-labelling data from Barnes et al. | Supporting |
| `08_fulltext_expression_filter.py` | Full-text filtering on expression evidence | Current |
| `10_build_secondary_sphere_worklist.py` | Assemble the secondary-sphere worklist | Current |
| `11_build_unresolved_pipeline_queue.py` | Queue candidates that could not be resolved | Current |

The three evidence extractors (`01b`, `03c`, `05`) feed independent evidence
streams into the four-tier scheme in `01-biogrid-extraction.md`: literature,
imaging-based localisation, and proximity labelling. None is sufficient alone;
the tiers combine them.

## `scripts/01_biogrid/` — interaction extraction

| Script | Role | Status |
|---|---|---|
| `01_biogrid_extract.py` | Primary interactor pull from the BioGRID API | Current |
| `02_biogrid_secondary_extract.py` | Second-shell interactors | Current |

Both were developed locally. `01_biogrid_extract.py` was verified to parse
(458 lines).

## `scripts/02_ligand_data/` — building the matrix

| Script | Role | Status |
|---|---|---|
| `ligand_matrix_step1_chembl_local.py` | ChEMBL activity pull | Current |
| `ligand_matrix_step2_bindingdb_local.py` | BindingDB pull | Current |
| `ligand_matrix_step2b_manual_bindingdb.py` | Manual recovery for refused targets | Current, Colab-derived |
| `ligand_matrix_step2b_retry_failed_via_curl_local.py` | curl retry | Current |
| `ligand_matrix_step2c_curl_json_import.py` | Import recovered JSON | Current, Colab-derived |
| `kdm1a_step3_pdb_pubchem_fetch_local.py` | PDB and PubChem fetch | Current |
| `kdm1a_step4_merge_pdb_pubchem_v3_local.py` | Merge PDB/PubChem | Current (v3) |
| `kdm1a_step5_chembl_functional_fetch_local.py` | ChEMBL functional assays | Current |
| `kdm1a_step6_merge_chembl_functional_v4_local.py` | Merge functional data | Current (v4) |
| `ligand_matrix_step3_merge_classify_export_local.py` | Merge, classify, export | Current |
| `kdm1a_gapfill_step1_fetch_local.py` | Second pass for sparse targets | Current |
| `kdm1a_gapfill_step2_merge_into_v2_local.py` | Merge the gap-fill | Current |
| `step1_build_multitask_dataset.py` | Long → wide reshape | Current |
| `kdm1a_step7_build_kdm1a_binder_model_local.py` | Classical-ML single-task baseline | Baseline only |
| `kdm1a_step8_scaffold_diversity_local.py` | Scaffold diversity per protein | Supporting |

The two Colab-derived scripts contained `!pip` magic, which is not valid
Python. The magic lines are commented out so the files parse; the dependency
is declared in `environment.yml`.

`kdm1a_step7` produces the classical-ML baselines in `05-evaluation.md` and
`kdm1a_binder_model.joblib`. It is **not** the sphere model.

## `scripts/03_training/` — decoys, split, training

| Script | Role | Status |
|---|---|---|
| `kdm1a132_step0b_decoy_generation.py` | DUD-E-style property-matched decoys | Current |
| `kdm1a132_step1c_scaffold_stratified_split.py` | **The split used.** Scaffold-grouped iterative stratification | Current |
| `kdm1a132_step2_run_all_strategies.py` | Compare class-imbalance strategies | Current |
| `kdm1a132_custom_losses.py` | Focal loss, weighted BCE, MCC loss | Current |
| `kdm1a132_step3_evaluate_and_select.py` | Validation metrics, strategy selection | Current |
| `kdm1a132_step4_final_retrain_and_test.py` | Final retrain, locked test. **Run once** | Current |
| `compute_val_metrics.py` | Per-strategy validation metrics | Supporting |
| `kdm1a132_step1_build_locked_split.py` | Earlier split, before scaffold stratification | **Superseded** by `step1c` |
| `build_locked_splits.py` | Generic split helper used by the above | **Superseded** |

**`step1` and `build_locked_splits.py` are superseded.** They are kept because
the strategy-comparison runs reference them and removing them would make the
job history unreadable, but the split behind the published model is
`kdm1a132_step1c_scaffold_stratified_split.py`. Using `step1` would reintroduce the
scaffold leakage that `step1c` exists to prevent.

## `scripts/04_inference/`

| Script | Role | Status |
|---|---|---|
| `kdm1a132_predict_inference.py` | Scoring entry point. **Defines `TASK_COLS`** | Current |

## Superseded variants not carried into this repository

The working project contains `_colab` variants of several scripts and earlier
versions (`_v2`, `_v3`) of the merge steps. Only the current version of each is
included here. `kdm1a_step9_remine_nonbinders` exists as `_local`, `_colab`,
`_colab_v2` and `_colab_v3`; `_local` is what ran.

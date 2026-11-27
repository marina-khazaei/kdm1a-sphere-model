# Reproducing this work

Ordered steps, with runtimes and what each needs. Steps marked **Sockeye** need
the cluster; the rest run on a laptop.

```bash
conda env create -f environment.yml
conda activate kdm1a-sphere
```

Versions in `environment.yml` are pinned from the environment that produced
these results (Sockeye `chemeleon_env`, captured 26 November 2026).

---

## One environment variable

The PDB and PubChem fetch scripts put a contact address in their User-Agent,
which those services ask for so they can reach you about heavy usage. No
address is hard-coded, since these files are public:

```bash
export CONTACT_EMAIL="your.email@institution.edu"
```

Unset, it falls back to a placeholder. The scripts still run, but set it
before any large pull.

## Stage 0 — Protein set

`scripts/00_protein_set/`, documented in `docs/00-protein-set.md`.

All five ProtGPS scripts are present as of 26 November 2026, retrieved from
Sockeye: `build_813_sequences.py`, `run_protgps_inference.py`,
`submit_protgps_inference.sh`, `setup_protgps_env.sh`, `check_protgps_env.sh`.
Run `setup_protgps_env.sh` first, then `check_protgps_env.sh` to confirm the
environment, then submit with `submit_protgps_inference.sh`. GPU.

## Stage 1 — BioGRID extraction

`scripts/01_biogrid/01_biogrid_extract.py`. Minutes. Needs network access to the
BioGRID REST API. Parameters are in `docs/01-biogrid-extraction.md`.

## Stage 2 — Ligand data

`scripts/02_ligand_data/`, in order:

1. `ligand_matrix_step1_chembl_local.py` — ChEMBL activity pull
2. `ligand_matrix_step2_bindingdb_local.py` — BindingDB
   (`step2b_manual` / `step2c_curl_json_import` recover targets the API refuses)
3. `kdm1a_step3_pdb_pubchem_fetch_local.py` → `kdm1a_step4_merge_pdb_pubchem_v3_local.py`
4. `kdm1a_step5_chembl_functional_fetch_local.py` → `kdm1a_step6_merge_chembl_functional_v4_local.py`
5. `ligand_matrix_step3_merge_classify_export_local.py`
6. `kdm1a_gapfill_step1_fetch_local.py` → `kdm1a_gapfill_step2_merge_into_v2_local.py`
7. `step1_build_multitask_dataset.py` — long to wide

Hours, mostly waiting on APIs. Output: `KDM1A_132proteins_training_matrix.csv`,
29,512 × 132 plus five metadata columns.

SMILES are canonicalised with RDKit **before** pivoting. Skipping that splits one
compound across two rows with no error raised.

## Stage 3 — Decoys and split

`scripts/03_training/kdm1a132_step0b_decoy_generation.py` — ten
property-matched decoys per binder for the 67 proteins with no real negatives.
Random seed 0, so the set is reproducible. Decoys are written to their own file
and never merged into the real matrix.

`kdm1a132_step1c_scaffold_stratified_split.py` — scaffold groups are atomic;
groups are assigned by iterative stratification across all 132 tasks, 70/15/15.

Keep `kdm1a132_TEST_SET_RESERVED_scafstrat_DO_NOT_TOUCH.csv` out of every
training input.

## Stage 4 — Training — **Sockeye, GPU**

```
kdm1a132_step2_run_all_strategies.py     # compare imbalance strategies
kdm1a132_step3_evaluate_and_select.py    # pick one
kdm1a132_step4_final_retrain_and_test.py # final model
```

The final model was SLURM job **12580224**, 1h 10m on one GPU. It produced
`epoch=5-step=1938.ckpt`.

Expect this stage not to work first time. It did not: roughly twelve
consecutive jobs failed on 6 August 2026, including an out-of-memory, before
the multistrategy restructure succeeded five days later.

## Stage 5 — Inference

`scripts/04_inference/kdm1a132_predict_inference.py` defines `TASK_COLS`, the
fixed order of the 132 output heads, **with KDM1A last**. Import that list;
never redefine it. Reordering silently mislabels every per-protein probability
in every downstream file, with no error.

---

## What you cannot reproduce without the checkpoint

Everything downstream of stage 4. The checkpoint is at

```
/scratch/st-hkilgo01-1/mkhaza01/kdm1a132_scafstrat_decoy_12580224/
  strategy_runs/final_model/lightning_logs/version_0/checkpoints/epoch=5-step=1938.ckpt
```

**on scratch, which is purged on a schedule, and not yet copied to
`/arc/project/`.** Short of retraining, it is irreplaceable.

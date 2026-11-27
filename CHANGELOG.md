# Changelog

## 1.0.0 — 27 November 2026

First release.

### Contents
- Protein-set derivation: BioGRID, IntAct, OpenCell, BioID and Complex Portal
  interaction records; ProtGPS compartment scoring; evidence filtering; and
  the ligand-availability selection rule.
- Ligand data assembly from ChEMBL, BindingDB, PDB and PubChem, and the
  29,512 × 132 training matrix.
- DUD-E style property-matched decoy generation for proteins without measured
  negatives.
- Scaffold-grouped iterative stratified split, 70/15/15.
- chemprop v2 training with CheMeleon pretrained message passing, 132 output
  heads, class-imbalance strategy comparison, and the final model (SLURM job
  12580224).
- Test-set evaluation with per-task metrics and no-skill baselines.
- Inference entry point, defining the fixed `TASK_COLS` order.

### Verification
- The selection rule reproduces the 132-protein set by exact set equality
  (`scripts/00_protein_set/verify_selection_rule.py`).
- The tier file, the training matrix columns and the screening output columns
  are identical.
- All matrix counts re-derived from the matrix itself.
- Reported test metrics re-derived from `FINAL_TEST_RESULTS.json`.
- Every committed script executes against real inputs.

### Environment
- Pinned from the environment that produced these results: chemprop 2.3.1,
  RDKit 2026.3.4, torch 2.5.1, Lightning 2.6.5, numpy 2.4.6, pandas 3.0.5,
  scikit-learn 1.9.0, scipy 1.17.1.

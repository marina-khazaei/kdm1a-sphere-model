# Data sources

Every external database used, and the scripts that query it.

## Rule

Each source is pulled separately and merged, so a failure in one does not
silently truncate the others. Record the access date on any future pull —
ChEMBL and BindingDB grow over time, so a later pull will not reproduce this
matrix exactly.

## Sources

| Source | Purpose | Scripts |
|---|---|---|
| **BioGRID** | Protein–protein interaction records for KDM1A | `scripts/01_biogrid/01_biogrid_extract.py`, `02_biogrid_secondary_extract.py` |
| **IntAct, OpenCell, Complex Portal, Barnes 2022 BioID** | Secondary-sphere interaction candidates | `scripts/00_protein_set/10_build_secondary_sphere_worklist.py` |
| **ProtGPS** (Datar et al. 2025) | Compartment localisation prediction | `scripts/00_protein_set/run_protgps_inference.py` |
| **ChEMBL** | Measured binding and functional activity | `ligand_matrix_step1_chembl_local.py`, `kdm1a_step5/6_*`, `kdm1a_gapfill_step1_*` |
| **BindingDB** | Measured binding affinity | `ligand_matrix_step2_bindingdb_local.py`, `step2b`, `step2c` |
| **RCSB PDB / PubChem** | Structures and compound records | `kdm1a_step3/4_*` |
| **CheMeleon** | Pretrained message-passing weights | cached at `~/.chemprop/chemeleon_mp.pt` |

BindingDB's API failed intermittently on some targets; those were re-fetched
by curl and imported from JSON, which is what `step2b` and `step2c` do.

## Contact address

The PDB and PubChem scripts put a contact address in the User-Agent, which
those services request. Set it in your environment:

```bash
export CONTACT_EMAIL="your.email@institution.edu"
```

## Versions

Pinned in `environment.yml` from the environment that produced these results:
chemprop 2.3.1, RDKit 2026.3.4, torch 2.5.1, Lightning 2.6.5, numpy 2.4.6,
pandas 3.0.5, scikit-learn 1.9.0, scipy 1.17.1.

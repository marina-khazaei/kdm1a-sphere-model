# Data sources

Where every input came from, and what to know before re-pulling it.

## Protein interactions — BioGRID

Public protein–protein interaction database. Queried through the REST API for
KDM1A interactors; exact parameters and the four-tier evidence scheme are in
`01-biogrid-extraction.md`.

Scripts: `scripts/01_biogrid/01_biogrid_extract.py`,
`02_biogrid_secondary_extract.py`.

Both were developed locally rather than on Sockeye. `01_biogrid_extract.py`
was verified to parse (458 lines). The supporting extracts
(`biogrid_invitro_direct_candidates.csv`, `kdm1a_all_evidence_merged.csv`,
`kdm1a_master_protein_level.csv`) are in `results/`.

**Known ambiguity:** the evidence filter has an unresolved case-sensitivity
question with two defensible readings. An `Experimental_System` value count
would settle which applied. Both readings are described in
`01-biogrid-extraction.md`.

## Compartment localisation — ProtGPS

Datar et al. 2025. Sequence-based prediction across 12 subcellular
compartments. 691 of 813 candidates matched. See `02-protgps-compartments.md`.

Installed in its own environment via
`scripts/00_protein_set/setup_protgps_env.sh`; not a dependency of
`environment.yml`.

Experimental localisation evidence was collected alongside the predictions:
`KDM1A_experimental_localization_master.csv`,
`KDM1A_experimental_localization_FULL813.csv`, with disagreements recorded in
`KDM1A_localization_conflicts.csv` rather than resolved silently.

## Ligand activity — ChEMBL

Primary source of measured binding and functional activity.

| Script | Role |
|---|---|
| `ligand_matrix_step1_chembl_local.py` | main activity pull |
| `kdm1a_step5_chembl_functional_fetch_local.py` | functional assay data |
| `kdm1a_step6_merge_chembl_functional_v4_local.py` | merge |
| `kdm1a_gapfill_step1_fetch_local.py` | second pass for sparse targets |

Accessed through `chembl-webresource-client`.

## Ligand activity — BindingDB

| Script | Role |
|---|---|
| `ligand_matrix_step2_bindingdb_local.py` | main pull |
| `ligand_matrix_step2b_manual_bindingdb.py` | targets the API refused |
| `ligand_matrix_step2b_retry_failed_via_curl_local.py` | curl retry |
| `ligand_matrix_step2c_curl_json_import.py` | import the recovered JSON |

**The API failed intermittently on some targets.** Those were re-fetched by
hand with curl and imported from JSON, so a fresh pull may not return an
identical set. The retry scripts exist because of this and are worth reading
before repeating the pull.

Both `step2b_manual` and `step2c` were Colab cells; their `!pip` magic lines
have been commented out so the files parse as Python.

## Structures and compounds — RCSB PDB and PubChem

| Script | Role |
|---|---|
| `kdm1a_step3_pdb_pubchem_fetch_local.py` | fetch |
| `kdm1a_step4_merge_pdb_pubchem_v3_local.py` | merge |

Also the source for the FAD-pocket measurement in the companion repository,
which uses PDB entries 5LHH, 2Z3Y, 2XAJ, 2HKO and 7E0G.

## What the merge produced

Verified against `multitask_build_summary.csv`:

| | |
|---|---|
| Raw rows | 428,013 |
| Unparseable SMILES dropped | 7 |
| Molecules dropped, bad scaffold | 39 |
| Binder/non-binder conflicts dropped | 0 |
| Pairs kept | 427,952 (274,942 binder, 153,010 non-binder) |
| Unique molecules | 293,346 |
| UniProt targets | 1,721 |
| Fill | 0.085% |

Restricting the 1,721 targets to the 132 sphere proteins gives the training
matrix: 29,512 × 132, with 28,572 ones and 10,797 zeros.

## Pretrained weights — CheMeleon

Pretrained message-passing weights for chemprop, cached at
`~/.chemprop/chemeleon_mp.pt` and downloaded on first use. Not committed.

## Versions

`environment.yml` is pinned from the environment that produced these results —
Sockeye `chemeleon_env`, captured 26 November 2026: chemprop 2.3.1, RDKit
2026.3.4, torch 2.5.1, Lightning 2.6.5, numpy 2.4.6, pandas 3.0.5,
scikit-learn 1.9.0, scipy 1.17.1.

**Database access dates were not recorded**, which means a re-pull may differ
from the matrix in this repository through database growth alone. Record the
date on any future pull.

# Stage 2 — Compartment scoring

Scores each candidate protein for subcellular compartment localisation.

Method: ProtGPS (Datar et al. 2025)
Scripts: `scripts/00_protein_set/setup_protgps_env.sh`,
`check_protgps_env.sh`, `build_813_sequences.py`,
`run_protgps_inference.py`, `submit_protgps_inference.sh`

## Rule

ProtGPS predicts, from sequence, a score for each of **12 compartments**:
nuclear speckle, P-body, PML body, post-synaptic density, stress granule,
chromosome, nucleolus, nuclear pore complex, Cajal body, RNA granule, cell
junction, transcriptional.

Candidates are compared against the seed proteins' profiles **seed by seed**,
using cosine, Pearson and Spearman similarity plus Euclidean distance. The
seeds are not averaged into a single signature, because they span several
compartments and an average would represent none of them.

Compartment scoring informs candidate ranking. It does not determine the
final set — that is the ligand-availability rule in `00-protein-set.md`.

## Run

Order: `setup_protgps_env.sh` → `check_protgps_env.sh` →
`build_813_sequences.py` → `submit_protgps_inference.sh`. GPU.

ProtGPS installs into its own environment and is not a dependency of
`environment.yml`.

**691 of 813 candidates matched the ProtGPS proteome and were scored.**

## Outputs

| File | Contents |
|---|---|
| `KDM1A_compartment_master_table.csv` | 12 compartment scores per protein, plus interaction-evidence flags |
| `KDM1A_seed_compartment_signature.csv` | seed profiles |
| `KDM1A_proteins_ranked_by_MAX_individual_seed_similarity.csv` | ranking by best per-seed similarity |
| `compartment_threshold_sensitivity.csv` | how the set changes with the cut-off |

Experimental localisation was collected alongside the predictions:
`KDM1A_experimental_localization_master.csv`.

## Validation

`scripts/00_protein_set/validate_proximity_metric.py` scores known complex
members against each other, as a check on whether the similarity metric
recovers established associations.

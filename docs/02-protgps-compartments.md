# Stage 2 — Compartment scoring with ProtGPS

BioGRID says which proteins interact with KDM1A. It does not say which of them
share a *compartment* with it. That second question is what makes the sphere a
protein set rather than an interaction list, and ProtGPS is what
answers it.

Scripts: `scripts/00_protein_set/`
Method: ProtGPS (Datar et al. 2025)

## What ProtGPS does

ProtGPS predicts, from sequence, how likely a protein is to localise to each of
**12 subcellular compartments**, including the membraneless ones that matter
here. Each protein gets a score per compartment rather than a single label, so
proteins can be compared on compartment *profile* instead of a yes/no call.

## How it was run

| Script | Role |
|---|---|
| `setup_protgps_env.sh` | builds the ProtGPS conda environment |
| `check_protgps_env.sh` | verifies the environment before submitting |
| `build_813_sequences.py` | assembles FASTA sequences for the 813 candidates |
| `run_protgps_inference.py` | scoring |
| `submit_protgps_inference.sh` | SLURM submission wrapper |

ProtGPS is installed into its own environment, not the chemprop one — it is not
a pip dependency of this project and cannot be added to `environment.yml`.

Run order: `setup_protgps_env.sh` → `check_protgps_env.sh` →
`build_813_sequences.py` → `submit_protgps_inference.sh`.

**691 of the 813 candidates were matched and scored.** The remainder had no
usable sequence or no resolvable identifier; `protgps_unmatched_proteins.csv`
and `KDM1A_unmatched_resolved.csv` record them.

## From scores to a protein set

The seed is KDM1A itself. Candidate proteins were compared against the seed's
compartment profile, and that similarity — combined with the BioGRID evidence
tiers from stage 1 — produced the ranking that the final selection drew from.

One decision worth stating because the alternative is tempting: **the 12 seed
proteins were scored individually, not merged into a single averaged
signature.** Averaging first would have blurred genuinely different compartment
profiles into one artificial mean that matches no real protein.
`KDM1A_seed_signature_methodology_revision.md` records the change and why.

Similarity was computed per-seed and then taken as a maximum across seeds, so
a protein resembling any one seed strongly is not penalised for differing from
the others. `KDM1A_proteins_ranked_by_MAX_individual_seed_similarity.csv` is
the output.

## Outputs

| File | Contents |
|---|---|
| `KDM1A_compartment_master_table.csv` | per-protein scores across all 12 compartments |
| `KDM1A_compartment_scores_merged.csv` | scores merged with interaction evidence |
| `KDM1A_seed_compartment_signature.csv` | the seed profile |
| `KDM1A_proteins_ranked_by_compartment_similarity.csv` | ranking by profile similarity |
| `KDM1A_compartment_enrichment_results.csv` | enrichment statistics |
| `KDM1A_vs_12_compartments_uniqueness.csv` | how distinctive the KDM1A profile is |
| `compartment_threshold_sensitivity.csv` | how the set changes with the threshold |
| `protgps_predictions.png`, `protein_protgps_umap.png` | figures |

## Caveats

**ProtGPS predicts from sequence.** It is a model, not a measurement. Where
experimental localisation data existed it was used alongside — see
`KDM1A_experimental_localization_master.csv` and the conflict files, which
record disagreements between predicted and observed localisation rather than
silently preferring one.

**The threshold is a choice.** `compartment_threshold_sensitivity.csv` exists
precisely because the cut-off is not given by the method, and
`KDM1A_compartment_summary_threshold0.5_README.md` documents the one used. How
much the final 132 depends on that choice is an open question — see
`open-questions.md`.

**The final step is a ligand-data filter, not a compartment one.** After
evidence filtering, candidates were carried into the v4 ligand matrix and the
final set is those with at least one measured binder — verified by exact set
equality. The protein count at the intermediate evidence-filtering stage was
not recorded.

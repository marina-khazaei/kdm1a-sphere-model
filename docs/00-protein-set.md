# Stage 0 — Protein set

Defines the 132 proteins the model predicts against.

Scripts: `scripts/00_protein_set/`, `scripts/01_biogrid/`

## Rule

A protein is in the final set if it has **at least one measured binder** in
the v4 ligand matrix. A protein with no measured binder has no positive class
and cannot be a task in a binding classifier.

```
813 candidates  →  691 ProtGPS-matched  →  238 in the v4 ligand matrix
                →  132 with ≥1 measured binder
```

Verified by exact set equality against
`results/kdm1a_v4_full_binder_summary.csv` (238 proteins). Re-derive with
`scripts/00_protein_set/verify_selection_rule.py`.

## Stages

| Step | Action | Result |
|---|---|---|
| 0.1 | Interaction records from BioGRID, IntAct, OpenCell, Barnes 2022 BioID, Complex Portal | 813 candidates |
| 0.2 | ProtGPS compartment scoring across 12 compartments | 691 matched |
| 0.3 | Similarity to 12 seed proteins, scored individually rather than averaged | ranking |
| 0.4 | Evidence filtering: UniProt cross-check, removal of overexpression-only support, full-text screening | candidate pool |
| 0.5 | Ligand data collection | 238 proteins |
| 0.6 | **≥ 1 measured binder** | **132** |

Seed proteins were compared individually because the 12 span several
compartments; an averaged signature would represent none of them.

## Thresholds compared

| Rule | Proteins |
|---|---|
| **≥ 1 binder (adopted)** | **132** |
| ≥ 2 binders | 91 |
| ≥ 3 binders | 71 |
| ≥ 5 binders | 48 |
| ≥ 10 binders | 37 |
| ≥ 10 binders and ≥ 10 non-binders | 29 |

The stricter rule is implemented in
`scripts/00_protein_set/kdm1a_filter_support_threshold_colab.py`.

## Tiers

| Tier | Count |
|---|---|
| Primary (direct KDM1A interactors) | 50 |
| Secondary (one hop out) | 81 |
| Seed (KDM1A) | 1 |

File: `results/KDM1A_132proteins_sphere_tier_CURRENT.csv`

## Consistency

The tier file, the training matrix columns and the screening output columns
contain the same 132 proteins.

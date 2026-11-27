# Changelog

## 2026-11-26 — evidence audit and documentation review

### Reviewed
- Protein selection methodology against the recorded inclusion criteria.
- All 132 proteins against their documented evidence.
- Both repositories' structure, READMEs, scripts and documentation.

### Added
- `docs/protein-selection-assessment.md` — assessment of the proximity-score
  discrepancy. Finding: the ProtGPS similarity metric fails positive controls
  and is independent of evidence strength; it cannot be used to judge the
  protein set.
- `docs/protein-evidence-audit.md` and `results/protein_evidence_audit.csv` —
  per-protein evidence, references, inconsistencies and disposition.
- `docs/protein-list-revision.md` and
  `results/KDM1A_132proteins_tier_REVISED.csv` — proposed revision alongside
  the unmodified original.
- `docs/model-revision-plan.md` — implications and a versioned retraining plan.
- `docs/workflow-guide.md` — the implemented pipeline, end to end.
- `scripts/00_protein_set/validate_proximity_metric.py` — reproduces the
  positive-control test.

### Changed
- Removed the "Why 132 proteins" section and the biomolecular-condensate
  framing from both READMEs, replaced with a factual scope statement.
  *Justification: requested; the repositories document computational work and
  the hypothesis was not tested here.*
- Rewrote hypothesis-framed passages in `status.md`, the screening,
  fluorescence and assay-interference documents to describe what was computed.
  *Justification: same. Selection by mean predicted binding is stated as the
  criterion it is, without a mechanistic claim.*
- Stage 9 retitled from "Fluorescent hits as candidate tracers" to
  "Fluorescence prediction over the hits".

### Not changed
- The protein list. The audit found no protein failing the inclusion criteria.
  *Justification: 127 retain, 1 reclassify, 0 exclude. Revising an
  evidence-derived list to satisfy a metric that scores co-crystallised complex
  members at cosine 0.0001 would substitute a weaker signal for a stronger one.*
- The model, datasets, configurations, splits, checkpoint and all results.
  *Justification: the one proposed change is a tier label, which is metadata
  and not a model input. No retraining is implied.*
- Original files. Every original remains in place and unmodified.

### Open — requires your decision
- CDKN1A tier: reclassify to Secondary, or supply the direct-interaction
  evidence supporting Primary.
- The 120 → 132 rule: supply it, or it is documented as unreconstructable.
- GCN1, RIGI, VARS1: confirm intentional inclusion without compartment scoring.
- 28 unresolved `manual_review_flag` entries.
- CNOT12: in the protein set, absent from the training matrix.
- Repository name `kdm1a-condensate-project` still carries the framing removed
  from its contents. Rename if wanted.

## [Unreleased] - 2026-11-26

First assembly of this repository from the project record.

### Added
- Stage documentation sourced from `sacct` job records, per-chunk statistics
  files and direct file reads.
- Provenance table mapping SLURM job IDs to outputs.
- Limitations and open-questions documents.
- `environment.yml` and `.gitignore`.

### Fixed
- Removed personal email addresses from `#SBATCH --mail-user` directives.
- Neutralised Colab `!pip` magic in two `.py` files that could not be parsed by
  Python as committed.
- Corrected screening-stage script names that did not match the files present.

### Resolved since first assembly
- Retrieved the five ProtGPS scripts from Sockeye; the protein-set stage is now
  reproducible.
- Retrieved launch_1.6B_scoring.slurm *(companion repo)*.
- Pinned every dependency from the Sockeye `chemeleon_env` that produced these
  results (chemprop 2.3.1, RDKit 2026.3.4, torch 2.5.1, Lightning 2.6.5).
- Backed up the trained checkpoint from purgeable scratch to
  `/arc/project/st-hkilgo01-1/mkhaza01/checkpoints/` (108 MB).

### Known gaps
- Several stage documents are not yet written; see the audit report.
- Some scripts are present but not yet referenced from any document.

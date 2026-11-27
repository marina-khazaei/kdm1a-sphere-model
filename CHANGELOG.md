# Changelog

## 2026-11-27 (later) — independent audit

### Selection rule recovered and verified
- **The 132 are exactly the proteins in the v4 ligand matrix with at least one
  measured binder.** Verified by set equality against
  `kdm1a_v4_full_binder_summary.csv` (238 proteins); all 132 per-protein
  counts match. Funnel: 813 candidates -> 238 with ligand data -> 132 with
  >=1 binder.
- The earlier retraction of this explanation is **itself withdrawn**. It had
  been tested against `multitask_target_columns.txt`, which belongs to a
  different build.
- Stricter thresholds were explored and not adopted:
  `kdm1a_filter_support_threshold_colab.py` implements >=10 binders and >=10
  non-binders, which retains 29.

### Cross-project contamination identified
- `Evidence_Long_Format.csv`, `Target_Mapping.csv`,
  `multitask_target_columns.txt`, `target_column_support_counts.csv` and
  `multitask_build_summary.csv` belong to the **apoptosis / cell-death**
  stream, not this project. Recorded in `docs/data-provenance.md`.
- No model, dataset or result was affected; the contamination reached only
  explanatory text and one discarded exploratory comparison.

### Added
- `docs/audit-report.md` — 14 errors, root causes, error-impact analysis,
  independent QC, and what remains supported.
- `docs/data-provenance.md` — dataset-to-analysis mapping and an
  other-projects exclusion list.
- `scripts/00_protein_set/verify_selection_rule.py` — independent
  re-derivation of the 132; exits non-zero on mismatch.
- `results/kdm1a_v4_full_binder_summary.csv`.

### Regenerated
- Nothing. No model output, dataset, split, checkpoint or metric depended on
  any of the errors; all lay in documentation or in analysis that fed nothing.

## 2026-11-27 — retraction and correction

### Retracted
- **The explanation that the 132 were selected by ligand-data availability.**
  The supporting test was invalid: it compared the candidate list against
  `multitask_target_columns.txt`, which describes a different, broader build
  containing neither KDM1A nor HDAC1. *Why 682 candidates were excluded is not
  recoverable from the files in this project.* What remains established is
  only what they were not selected on: evidence strength.

### Corrected
- **`multitask_build_summary.csv` describes an intermediate build, not the
  final matrix.** Its 1,721-target companion list lacks KDM1A and HDAC1, and
  per-protein counts differ from the final matrix (RBBP4: 2 binders there,
  676 in the matrix). The 428,013 / 1,721 / 293,346 figures are now labelled
  as upstream provenance rather than as the matrix's composition. The matrix's
  own counts — 29,512 compounds, 28,572 positives, 10,797 negatives — were
  read directly from the file and are unaffected.
- **`Evidence_Long_Format.csv` belongs to the cell-death dataset**
  (RIPK1, PARP1, caspases; 54,773 rows, 27 targets, zero overlap with the
  132) and is not evidence for this project.

### Applied
- CDKN1A reclassified Primary → Secondary in
  `results/KDM1A_132proteins_sphere_tier_CURRENT.csv`; the unmodified original
  is kept as `..._ORIGINAL.csv`. Model unaffected — tier is metadata.

### Added
- `docs/review-flags.md` — all 25 unresolved curation flags tabulated with
  method, experimental system, publication and record counts, and ligand data,
  plus what a literature read would settle.

### Repository 1 housekeeping
- README: removed the title block, the score-reading subsection and the
  contact section. The score-reading caution remains in `docs/06-inference.md`
  and `docs/limitations.md`.
- Former external-storage folder folded into `scripts/01_biogrid/` and
  `results/`; all external-storage references removed.

## 2026-11-26 (later) — autonomous verification pass

### Verified
- **45 quantitative claims re-derived from source files. 0 mismatches.**
- **8 of 8 committed scripts executed end to end; all passed.**
- All committed Python parses; all shell/SLURM syntactically valid.
- FAD result re-run against cached structures: 6X0/5LHH at 3.40 A, 29 pairs.
  2XAJ returns 1.50 A for a covalent adduct, validating the distance bands.

### Added
- `docs/verification-report.md` — what was checked, and the ten errors found.
- `docs/literature-evidence.md` — the curated PMID-backed evidence files, and
  what proximity labelling does and does not demonstrate.
- `results/KDM1A_module_literature_evidence.csv` (19 publications, 24 genes),
  `KDM1A_spatial_neighbourhood_paper_evidence.csv`,
  `KDM1A_final_evidence_categories_master.csv`,
  `conservation_results_132_ranked.csv`.
- Conservation stage documented from verified output: 83 Strong, 39 Moderate,
  10 Weak; co-orthologues in 30; KDM1A ranks 49 of 132.
- Per-protein column analysis of the screening output
  (`14-per-protein-column-analysis.md`).

### Corrected
- **CNOT12, located precisely.** Tier file, training matrix and screening
  output are identical. The *conservation results* differ: they contain
  CNOT12 and omit TNKS1BP1. *An earlier correction said the discrepancy did
  not exist; that was itself wrong.*
- **Seven of twelve seed proteins are not in the model** — GFI1, GFI1B,
  HMG20A, HMG20B, PHF21A, RCOR2, ZMYM2. HMG20B, PHF21A and ZMYM2 are core
  CoREST subunits with structural evidence. The five that are modelled are the
  five with substantial ligand data. *The reason for the omission is not
  recorded in the files.*

### Triaged
- 29 manual-review flags (not 28; the symbol fix added one). 4 resolvable from
  recorded evidence; **25 need the supporting publications read** and are
  listed. All 29 carry method-level evidence and none was removed.

### Decisions taken without consultation
- Retained all 132 proteins. No protein failed the inclusion criteria.
- Reclassified CDKN1A Primary to Secondary on recorded evidence
  (co-localization only). **Applied to the current tier file 27 Nov 2026.**
- Did not remove the manual-review-flagged proteins: all carry method-level
  evidence, and the flag is a bookkeeping marker.
- Did not re-run the conservation step to fix the CNOT12/TNKS1BP1
  substitution: it needs cluster time and changes no model output.

### Unchanged
- The model, datasets, splits, checkpoint, configurations and all results.
- Every original file.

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

### Applied after review
- **CDKN1A reclassified Primary → Secondary.** Sole evidence is
  Co-localization (1 publication, Low confidence), which does not support a
  direct-interactor tier. Retained in the set. *Supply a direct-interaction
  citation to restore Primary.*
- **RIGI, VARS1, GCN1: evidence recovered.** An earlier pass reported them as
  unevidenced; that was a gene-symbol join failure. They are recorded under
  DDX58, VARS and GCN1L1 respectively, all Medium confidence with AP-MS or
  proximity labelling. The audit script now resolves HGNC renames.
- **131 of 132 proteins carry method-level experimental evidence.** No protein
  was removed.
- **CNOT12 discrepancy withdrawn.** The tier file and training matrix were
  compared directly: both contain the same 132 proteins, symmetric difference
  empty. CNOT12 is in neither. The previously documented 131-vs-132 mismatch
  does not exist.

### Open — requires your decision
- The protein count at the evidence-filtering stage was never recorded. The
  selection rule itself is now verified.
- The 28 `manual_review_flag` entries: all 28 carry method-level evidence and
  are retained. What is outstanding is assigning each a final evidence
  category in place of `Unresolved`, which requires reading the supporting
  publications.
- CDKN1A: **reclassified to Secondary, applied.** A direct-interaction
  citation would be needed to restore Primary.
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

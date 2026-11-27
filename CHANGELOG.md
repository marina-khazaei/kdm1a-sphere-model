# Changelog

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

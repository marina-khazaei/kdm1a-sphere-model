# Limitations

What this model cannot tell you, and where the pipeline is weakest.

## The model

**67 of 132 proteins have no real negative measurements anywhere** in ChEMBL,
BindingDB or the PDB. Their task heads are trained against synthetic
property-matched decoys. Decoy-derived performance is reported next to, never
instead of, real-data performance — a decoy is an assumption, not a measurement.

**The label matrix is about 99% empty**: 3,856,215 blank cells against 28,572
ones and 10,797 zeros. Chemprop loss-masks blanks, which is the right handling,
but it means per-task confidence varies enormously and an aggregate
"performance across 132 proteins" figure is misleading unless it also says how
many tasks were scoreable.

**Scaffold generalisation costs about two points of AUC.** Single-task
performance falls from 0.9369 ± 0.0178 under random cross-validation to
0.9155 ± 0.0471 under scaffold cross-validation. The second number is the
honest one for unfamiliar chemistry.

**A 0.5 threshold is not a binding prediction.** Applied to a random commercial
library, roughly 24% of compounds clear KDM1A ≥ 0.5.

## Evaluation power

Of 132 task heads, only **44** could be scored at all; the other 88 had a
single class in the test split. Of those 44, **14 have two or fewer compounds
in one class**, and **6 land exactly on their no-skill floor** — degenerate
cases where PR-AUC collapses onto prevalence.

**15 tasks have at least ten compounds in both classes.** That is the cohort
where the metric means something, and it is 11% of the model's outputs. The
model does well there (1.58× the no-skill floor) and nothing scored below
chance anywhere, but most of the 132 heads remain unvalidated.

## The data

- 14 of 29,512 rows carry a BindingDB identifier with no structure and are
  unusable. Drop them explicitly rather than silently.
- Conflicting measurements, where the same protein–molecule pair is reported
  both as binder and non-binder, are dropped and counted in
  `multitask_build_summary.csv`.
- Some BindingDB targets were fetched by hand after the API failed
  intermittently. Repeating the pull may not return an identical set.

## The protein set

- The intermediate count between evidence filtering and the final 132 was
  never recorded. The final step itself is verified: ≥1 measured binder.
- The BioGRID evidence filter has an unresolved case-sensitivity ambiguity; both
  readings are set out in `01-biogrid-extraction.md`. An `Experimental_System`
  value count would settle it.

## Reproducibility

**The trained checkpoint lives on Sockeye scratch, which is purged on a
schedule, and has not been copied to `/arc/project/`.** Nothing downstream can
be reproduced without it short of retraining. This is the most urgent
operational risk in the project.

Environment versions are partly unpinned — see the notes in `environment.yml`.

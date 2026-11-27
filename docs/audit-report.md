# Audit report

Independent audit of the project from first data source to final outputs,
26–27 November 2026. Commissioned after unsupported conclusions and
cross-project data contamination were identified.

---

## Executive summary

**Fourteen material errors were found.** Twelve are corrected; two are
documented as unresolvable from the available files.

The most serious was **cross-project data contamination**: an apoptosis /
cell-death dataset sharing the project folder was used in an analysis and
cited in the documentation. It produced one wrong retraction and one wrong
provenance claim. No model, dataset or result was affected — the contamination
touched the *explanation* of the protein set, never the set itself.

**The model and its outputs are sound.** The training matrix, the trained
checkpoint, the locked test evaluation and the screening output were each
re-derived from source and matched exactly. No result required regeneration.

**The protein-selection rule has been recovered and verified.** It is
`N_binders >= 1` in the v4 ligand matrix, which reproduces the 132 by exact
set equality.

## 1. Errors found

### Blocking — affected a stated conclusion

| # | Error | Cause | Corrected |
|---|---|---|---|
| 1 | Chemprop single-task metrics (0.9515, 0.9369, 0.9155) reported | Traceable to no file in the project | Removed; verified classical-ML baselines substituted |
| 2 | Real test metrics absent entirely | `FINAL_TEST_RESULTS.json` never retrieved | Retrieved; PR-AUC 0.7597 and full per-task breakdown added |
| 3 | **Selection rule claimed without test** | Inference presented as finding | Rule found in `kdm1a_v4_full_binder_summary.csv`; verified by set equality |
| 4 | **Selection rule then wrongly retracted** | Tested against `multitask_target_columns.txt`, a **different project's** file | Retraction withdrawn; correct source identified |
| 5 | **`multitask_build_summary.csv` cited as the matrix's provenance** | Describes a broader intermediate build; RBBP4 has 2 binders there against 676 in the matrix | Relabelled as upstream provenance |
| 6 | **`Evidence_Long_Format.csv` treated as project evidence** | It is the cell-death dataset — RIPK1, PARP1, caspases, zero overlap with the 132 | Excluded; recorded in `data-provenance.md` |
| 7 | "Every task beat the no-skill baseline" | Six tasks sit exactly *on* their floor | Restated: 38 above, 6 at, 0 below |
| 8 | Four proteins reported unevidenced | Gene-symbol join failure (DDX58, VARS, GCN1L1) | Alias resolution added; all three are evidence-backed |

### Factual — numbers or descriptions wrong

| # | Error | Corrected to |
|---|---|---|
| 9 | Unique molecules 293,396 | 293,346 |
| 10 | Outside-sphere model "1,166 proteins" | 1,164 |
| 11 | Decoys "10 per binder across 67 proteins" | 1,708 decoys, 59 proteins; 8 received none |
| 12 | CNOT12 described as a tier-vs-matrix mismatch, then as non-existent | Both wrong: the **conservation results** differ, holding CNOT12 and omitting TNKS1BP1 |
| 13 | Screening doc named a prep script that does not exist under that name | Corrected to the real filename |
| 14 | Two `.py` files unparseable | Colab `!pip` magic removed; dependency declared in `environment.yml` |

## 2. Root causes

**A flat project folder holding two research streams.** The apoptosis and
KDM1A work share a directory and a naming convention. `Summary.csv`,
`Binary_Matrix.csv`, `Target_Mapping.csv` and `multitask_*` carry no project
marker, and two of them were picked up in error.

**Inference reported as finding.** Errors 3 and 4 were the same mistake in
opposite directions: a plausible explanation stated without a test, then
withdrawn on a test that used the wrong file. Neither was grounded in a
verified source at the time it was written.

**Identifier drift.** HGNC renames (DDX58→RIGI, VARS→VARS1, GCN1L1→GCN1) broke
a gene-symbol join and produced a false "unevidenced" result.

**Unverified inheritance.** Several figures were carried forward from earlier
sessions without re-derivation. Error 1 survived until a file-level search
found no source for it.

## 3. Error-impact analysis

| Error | Downstream dependencies | Outputs needing regeneration |
|---|---|---|
| 1 — phantom metrics | README headline, training doc | Documentation only. **None** |
| 2 — missing metrics | Evaluation doc, READMEs | Documentation only. **None** |
| 3, 4 — selection rule | Protein-set doc, workflow guide, audit narrative | Documentation only. The 132 never changed. **None** |
| 5 — build provenance | Ligand-data doc | Documentation only. Matrix counts read directly from the matrix. **None** |
| 6 — wrong dataset | One exploratory comparison, since discarded | **None** — it informed no reported result |
| 7 — baseline claim | Evaluation doc | Documentation only. **None** |
| 8 — symbol join | Evidence audit table, 3 dispositions | Audit table regenerated |
| 12 — CNOT12 | Protein-set doc, conservation doc | Documentation; conservation re-run would be needed to align the lists |

**No model output, dataset, split, checkpoint or metric required
regeneration.** Every error lay in documentation or in an exploratory analysis
that fed nothing. The model's own artefacts were verified unchanged.

## 4. Independent quality control

Checks performed as a reviewer trying to break the conclusions.

| Check | Method | Result |
|---|---|---|
| Does the selection rule actually reproduce the set? | Independent re-derivation, set equality | **Exact.** 132 == 132, all counts identical |
| Are the four protein lists consistent? | Pairwise set comparison | Tier == matrix == screening output; conservation differs by one substitution |
| Do reported matrix counts match the file? | Full recount of 3.9M cells | All match |
| Does the test-set file match the results file? | Per-task `n_test` comparison, 44 tasks | All match |
| Is the proximity metric valid? | Scored known co-crystallised complex members against each other | **Fails** — median within-complex cosine 0.2689 |
| Are the FAD thresholds fitted to the answer? | Covalent positive control, 2XAJ | Returns 1.50 Å against 6X0's 3.40 Å — thresholds hold |
| Did any figure come from the wrong dataset? | Identifier intersection with the 132 for every source file | Two contaminated files found (errors 5, 6) |
| Does every script run? | Executed all against real inputs | 8 of 8 pass |

### Attempts to disprove conclusions that survived

- The selection rule reproduces the set exactly, not approximately, and
  alternative thresholds give 91 / 71 / 48 / 37 / 29 — none near 132.
- The proximity-metric failure holds at every threshold tested and is
  independent of evidence strength.
- The per-protein finding (selection driven by decoy-trained heads) holds at
  every data cut: r ≈ 0 for heads with ≥1, ≥5, ≥10, ≥50 real negatives, and
  r = +0.58 for heads with none.

## 5. Conclusions that remain supported

| Conclusion | Status |
|---|---|
| The 132 = proteins with ≥1 measured binder in the v4 ligand matrix | **Verified** — exact set equality |
| The 132 is not an evidence ranking; excluded candidates are better evidenced | **Verified** — 46% vs 23% High confidence; 264 vs 12 direct |
| ProtGPS similarity cannot adjudicate this protein set | **Verified** — fails on co-crystallised complex members |
| Model test performance: macro PR-AUC 0.7597; 1.58× over baseline on the 15 interpretable tasks; KDM1A AUROC 0.9491 | **Verified** |
| The hit-selection criterion was driven by decoy-trained heads | **Verified** — r = +0.58 vs −0.02 |
| FAD forms part of the inhibitor pocket | **Verified** — 3.40 Å, 29 contacts, with a covalent control |
| Hits show broad predicted binding, not demonstrated selectivity | **Verified** — the outside-sphere test has not run |

## 6. Unresolved

| Item | Why |
|---|---|
| Whether "120 high-confidence" was ever a distinct stage | No file holds 120 proteins. The funnel that reproduces exactly is 813 → 238 → 132 |
| Conservation list substitution (CNOT12 / TNKS1BP1) | Needs the conservation step re-run on the tier-file list |
| 25 manual-review flags | Need the supporting publications read |
| Database access dates | Never recorded; unrecoverable |
| Outside-sphere, Boltz-2, TM-vec | Never run; need cluster time |
| 88 unvalidated task heads | Need cross-validated retraining |

## 7. Completion statement

Audited: every data source, the selection criteria, the matrix construction,
the split, the training record, the evaluation, the screening output, the
downstream analyses, and all documentation.

Verified by independent re-derivation: 45 quantitative claims, plus the
selection rule, the four protein-list comparisons and the FAD measurement.

Not claimed: anything on the unresolved list above. No result is reported in
this repository that was not produced by a run recorded in
`docs/provenance.md`.

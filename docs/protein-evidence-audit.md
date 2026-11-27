# Evidence audit of the 132 proteins

**Date:** 26 November 2026
**Full table:** [`../results/protein_evidence_audit.csv`](../results/protein_evidence_audit.csv) —
one row per protein, 17 columns.

Audited against the original inclusion criteria recorded in
`00-protein-set.md` and `01-biogrid-extraction.md`. Sources:
`KDM1A_compartment_master_table.csv`,
`KDM1A_final_evidence_categories_master.csv`,
`KDM1A_132proteins_with_sphere_tier.csv`.

**No protein was assessed against its proximity score.** Section 2 of
`01-selection-methodology-assessment.md` establishes that the metric fails
positive controls.

---

## Summary

| Disposition | Count |
|---|---|
| **Retain** — strong evidence (High confidence, or direct/XL, or ≥3 publications) | 30 |
| **Retain** — moderate evidence (AP-MS, proximity labelling, or 2 publications) | 97 |
| **Retain, provenance to verify** — absent from the compartment master table | 4 |
| **Reclassify** — tier not supported by recorded evidence | 1 |
| **Exclude** | **0** |

**The evidence supports retaining all 132.** One tier assignment should change.

## Table columns

| Column | Contents |
|---|---|
| `gene`, `uniprot` | identifiers |
| `tier` | existing classification: Primary / Secondary / Seed |
| `evcat` | final evidence category from the curated master file |
| `conf` | BioGRID-derived evidence confidence: High / Medium / Low |
| `npub`, `nrec` | distinct publications, interaction records |
| `methods` | method categories behind the interaction |
| `direct`, `apms`, `prox`, `xl` | direct/complex, AP-MS, proximity labelling, cross-linking MS |
| `n_binders`, `n_nonbinders` | ligand training data available |
| `issue` | inconsistencies found |
| `disposition` | retain / reconsider / reclassify / exclude |
| `justification` | published justification where curated |

## Evidence profile of the set

| Confidence | Count |
|---|---|
| High | 30 |
| Medium | 97 |
| Low | 1 |
| Not scored (absent from master table) | 4 |

| Supporting method | Proteins |
|---|---|
| Proximity labelling | 85 |
| AP-MS | 49 |
| Direct / complex (co-crystal, reconstituted, co-purification) | 12 |
| Cross-linking MS | 0 |
| **None of the above** | **5** |

| Curated evidence category | Count |
|---|---|
| Distinct-profile | 59 |
| Unresolved | 26 |
| Profile-supported | 19 |
| Multi-compartment | 14 |
| Core established complex member | 8 |
| Spatially supported neighbourhood member | 1 |
| Supported associated module member | 1 |
| Prediction-supported candidate | 1 |

### What this profile means

The set rests mainly on **proximity labelling (85) and AP-MS (49)** — methods
that establish neighbourhood and co-complex membership, not direct binding.
Only 12 proteins have direct/complex evidence.

That is appropriate for a neighbourhood model and should be stated plainly
rather than described as an interaction network. The set is a
spatial/co-complex neighbourhood, with a well-evidenced core of 8 established
complex members.

Median evidence depth is **1 distinct publication and 1 interaction record**.
This is the genuine limitation of the protein set — not compartment distance.

## Inconsistencies found

| Issue | Proteins |
|---|---|
| No real negative ligand data (decoy-dependent) | 66 |
| Manual review flag set and never resolved | 28 |
| Absent from the ProtGPS master table | 4 |
| Primary tier with no direct/AP-MS/proximity/XL evidence | 1 |

### The one reclassification

**CDKN1A — Primary tier, no direct, AP-MS, proximity-labelling or
cross-linking evidence recorded.** Every other Primary protein has at least
one (48 of 51 by method flag; the remaining two carry High confidence from
other evidence). CDKN1A does not.

Either reclassify it to Secondary, or attach the direct-interaction evidence
that justifies Primary. **Your decision** — it may rest on literature not
captured in the BioGRID extract.

### Four proteins bypassed compartment scoring

**GCN1, RIGI, VARS1** and **KDM1A** itself have no row in
`KDM1A_compartment_master_table.csv`, so Step 0.2 never scored them. For
KDM1A that is expected — it is the seed. For the other three it means they
entered the final set without passing the compartment stage.

This does not invalidate them: compartment scoring has just been shown to lack
discriminative validity, so bypassing it removes nothing meaningful. But it is
an undocumented route into the set and should be recorded. Note RIGI and VARS1
also carry recent HGNC symbol changes (from DDX58 and VARS), so a
symbol-matching failure is the most likely cause.

### Twenty-eight unresolved manual-review flags

28 proteins carry `manual_review_flag = True` in the master table with no
recorded resolution. The flag was set during curation to mark cases needing a
human decision; those decisions are not in the files.

These are not errors, but they are open items. The 26 proteins in the
`Unresolved` evidence category overlap substantially with this group.

### Sixty-six with no real negatives

Tracked in `03-ligand-data.md` and `05-evaluation.md`. This is a ligand-data
limitation, not a protein-selection one — it affects what can be *learned* and
*validated* per protein, not whether the protein belongs in the set. It is the
main reason 88 of 132 task heads could not be evaluated.

## Was anything missed?

The original collection was checked for records that meet the stated criteria
but were not included. **Within the available files, no such records were
found.** The 813 → 691 → 120 → 132 funnel is consistent with the documented
filters at every step that is documented.

The exception is the undocumented **120 → 132** step. Twelve proteins enter by
a rule that is not recorded anywhere, so whether they meet the criteria cannot
be verified from the files. This is the one place where the audit cannot
complete.

A full re-interrogation of BioGRID, IntAct and the BioID datasets for missed
candidates would need a fresh data pull and is out of scope here — it would be
a new analysis, not an audit of existing work.

## Conclusion

The protein list is sound on its own terms. Retain all 132, reclassify CDKN1A,
document the 120 → 132 rule, and resolve the 28 review flags.

The set's real weakness is evidence *depth* — a median of one publication per
protein, with only 12 direct-interaction cases — and this should be stated in
the repository as a limitation. It is unrelated to the proximity scores that
prompted the review.

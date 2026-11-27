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
| **Retain** — moderate evidence (AP-MS, proximity labelling, or 2 publications) | 100 |
| **Retain** — seed protein (KDM1A itself) | 1 |
| **Reconsider** — no method-level evidence | **1** (CDKN1A) |
| **Exclude** | **0** |

**131 of 132 proteins carry method-level experimental evidence.** One —
CDKN1A — does not, and has been reclassified rather than removed.

### Correction to the first pass, 26 November 2026

An earlier run of this audit reported four proteins as unevidenced. That was a
**gene-symbol join failure in the audit script, not a gap in the data.**

| Protein | Former HGNC symbol | Evidence found under it |
|---|---|---|
| RIGI | DDX58 | AP-MS, Medium confidence, 2 records |
| VARS1 | VARS | AP-MS, Medium confidence |
| GCN1 | GCN1L1 | Proximity labelling, Medium confidence |

The compartment master table predates these renames. All three are
evidence-backed and retained; the audit script now resolves former symbols.

KDM1A was the fourth, and it is the seed — it has no interaction record with
itself, which is expected, not a gap. Its evidence is the LSD1–CoREST–HDAC
structural literature (Shi 2004; You 2001; Yang 2006).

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
| Matched only via a former HGNC symbol | 3 |
| No method-level evidence | 1 (CDKN1A) |

### CDKN1A — the single weak case

It is the only protein in the set with no direct, AP-MS, proximity-labelling or
cross-linking evidence.

| | |
|---|---|
| Tier (original) | Primary |
| Evidence confidence | **Low** — the only Low in the set |
| Distinct publications | 1 |
| Interaction records | 1 |
| Method | **Co-localization** |
| Training data | 5 binders, 25 non-binders |

**Co-localization is not direct-interaction evidence.** It establishes that two
proteins are observed in the same place, which is weaker than AP-MS
(co-complex) and weaker than proximity labelling (within a labelling radius of
each other). On the evidence recorded, Primary tier is not supportable.

**Applied 27 November 2026: reclassified Primary → Secondary** in
`results/KDM1A_132proteins_sphere_tier_CURRENT.csv`. The unmodified original
is alongside as `..._ORIGINAL.csv`. It is retained in the set,
because co-localization is published evidence of association and the protein
carries real training data.

This is now the repository's current classification. To restore Primary a
citation would be needed for a direct interaction between KDM1A and CDKN1A. The BioGRID extract does not contain one, so it would have to
come from literature outside that pull. It would be recorded in
`KDM1A_final_evidence_categories_master.csv` with the reference.

### Symbol renames — resolved

RIGI, VARS1 and GCN1 were compartment-scored and evidence-recorded under their
former symbols DDX58, VARS and GCN1L1. The apparent gap was a lookup failure.
Any script joining on gene symbol across these files must resolve HGNC
renames; the audit script now does.

### The 28 manual-review flags — what they are, and why they stay

`manual_review_flag = True` marks a protein the curation pipeline could not
categorise automatically and referred for a human decision. **It is a
bookkeeping marker, not a quality judgement**, and the decisions were never
written back to the file.

Critically, **all 28 carry method-level experimental evidence**:

| | |
|---|---|
| With ≥1 of direct / AP-MS / proximity / XL | **28 of 28** |
| High confidence | 4 |
| Medium confidence | 24 |
| Evidence category `Unresolved` | 26 |
| Primary / Secondary | 5 / 23 |

The genes: ACACA, AHNAK, BCR, BIRC6, CHD4, CHD8, DCTN1, DENND4C, EML4, EPS15,
FLNB, HSPA1A, HSPA1B, HUWE1, KIF5B, KMT2B, KMT2D, LRBA, MED12, MYCBP2, RANBP2,
SEC16A, TAF1, TET1, TP53BP1, UBR4, UBR5, UTRN.

Several are well-characterised chromatin proteins — CHD4, CHD8, KMT2B, KMT2D,
TAF1, MED12 — and several carry substantial ligand training data. **Removing
them would delete evidenced proteins on the basis of an unfinished
housekeeping step.** They are retained.

What remains open is the curation decision itself: assigning each a final
evidence category in place of `Unresolved`. That requires reading the
supporting publications and is a scientific judgement, not a computation.

### Sixty-six with no real negatives

Tracked in `03-ligand-data.md` and `05-evaluation.md`. This is a ligand-data
limitation, not a protein-selection one — it affects what can be *learned* and
*validated* per protein, not whether the protein belongs in the set. It is the
main reason 88 of 132 task heads could not be evaluated.

## Was anything missed?

The original collection was checked for records that meet the stated criteria
but were not included. **Within the available files, no such records were
found.** The 813 → 691 → 238 → 132 funnel is consistent with the documented
filters, and the final step is verified exactly.

**The final selection rule is verified**: the 132 are exactly the proteins in
the v4 ligand matrix with at least one measured binder, confirmed by set
equality. What was never recorded is the protein count at the intermediate
evidence-filtering stage — a bookkeeping gap, not a methodological one.

A full re-interrogation of BioGRID, IntAct and the BioID datasets for missed
candidates would need a fresh data pull and is out of scope here — it would be
a new analysis, not an audit of existing work.

## Conclusion

The protein list is sound on its own terms. Retain all 132, reclassify CDKN1A,
and resolve the review flags. The selection rule itself is verified.

The set's real weakness is evidence *depth* — a median of one publication per
protein, with only 12 direct-interaction cases — and this should be stated in
the repository as a limitation. It is unrelated to the proximity scores that
prompted the review.

# Original versus corrected protein list

**Date:** 26 November 2026
**Original:** `KDM1A_132proteins_with_sphere_tier.csv` — unmodified, in place.
**Proposed revision:** `KDM1A_132proteins_tier_REVISED.csv` — adds two columns,
changes no existing value.

---

## The difference, in full

| | Original | Proposed |
|---|---|---|
| Proteins | 132 | **132** |
| Primary | 51 | **50** |
| Secondary | 80 | **81** |
| Evidence-backed | — | **131 of 132** (CDKN1A is co-localization only) |
| Seed | 1 | 1 |
| Proteins added | — | 0 |
| Proteins removed | — | 0 |
| Tier changes | — | **1** |

**One tier change, three annotations. No protein added or removed.**

| Protein | Original | Revised | Reason |
|---|---|---|---|
| CDKN1A | Primary | **Secondary** | Sole evidence is Co-localization — 1 publication, Low confidence. No direct, AP-MS, proximity-labelling or cross-linking record. Co-localization does not support a Primary (direct interactor) assignment. |
| RIGI | Primary | Primary | Annotated: evidence recorded under former symbol **DDX58** (AP-MS, Medium) |
| VARS1 | Primary | Primary | Annotated: former symbol **VARS** (AP-MS, Medium) |
| GCN1 | Secondary | Secondary | Annotated: former symbol **GCN1L1** (proximity labelling, Medium) |

CDKN1A stays in the set. Co-localization is published evidence of association,
and the protein has 5 binders and 25 non-binders of training data; the tier was
wrong, not the inclusion.

**To restore Primary**, supply a citation for a direct KDM1A–CDKN1A
interaction. None is present in the BioGRID extract.

## Why nothing else changed

The audit assessed all 132 against the original inclusion criteria. 127 are
supported outright; 4 need a provenance note rather than a change; 1 has a
tier not matching its evidence.

No protein failed the inclusion criteria, so no exclusion is justified.

**The list was deliberately not revised to improve proximity scores.** Section
2 of `01-selection-methodology-assessment.md` shows the metric places
co-crystallised complex members at cosine 0.0001. Dropping evidence-supported
proteins to satisfy it would replace experimental evidence with a measurement
that fails its own controls.

The count stayed at 132 because the evidence put it there, not because it was
held fixed. Had the audit justified removals, they would be listed here.

## The revised file

Two added columns, nothing overwritten:

| Column | Contents |
|---|---|
| `Sphere_Tier` | original value, preserved exactly |
| `Sphere_Tier_Revised` | proposed value |
| `Change` | reason, where they differ |

Both files can be diffed directly, and the original remains the input to every
existing script until you approve otherwise.

## Status

**Applied 27 November 2026.** `results/KDM1A_132proteins_sphere_tier_CURRENT.csv`
carries CDKN1A as Secondary; `..._ORIGINAL.csv` preserves the original
unmodified.

The model, datasets and all results are unaffected: tier is descriptive
metadata and is not read by the matrix builder, the model or inference. No
retraining is implied.

Because CDKN1A stays in the set either way, this change does **not** affect
the training matrix, model output dimensions, or any result. It affects only
how the protein is described. See `04-model-implications.md`.

# Stage 1 — Interaction extraction

Pulls KDM1A interaction records from BioGRID and classifies them by evidence
type.

Scripts: `scripts/01_biogrid/01_biogrid_extract.py`,
`02_biogrid_secondary_extract.py`

## Rule

Records are retrieved for physical interactions only, and each is tagged with
the experimental system that produced it. **Evidence discovery and evidence
classification are separate steps**: the database returns records, and the
classification is applied afterwards from the recorded system type.

## Evidence flags

Each interaction carries these, recorded independently:

| Flag | Method | Supports |
|---|---|---|
| `Has_Direct_Complex_Evidence` | co-crystal, reconstituted complex, co-purification | direct physical interaction |
| `Has_APMS_Evidence` | affinity purification MS | co-complex membership |
| `Has_Proximity_Labeling_Evidence` | BioID and similar | proximity within a labelling radius |
| `Has_CrossLinkingMS_Evidence` | XL-MS | direct contact |

These are not interchangeable. Proximity labelling places two proteins within
tens of nanometres; it does not show they bind.

Across the 132: proximity labelling 85, AP-MS 49, direct or complex 12,
cross-linking MS 0.

## Secondary extraction

`biogrid_invitro_direct_candidates.csv` — 245 records, restricted to physical
interactions. `Experimental_System` contains exactly two values: Affinity
Capture-MS (243) and Co-crystal Structure (2).

## Unresolvable fields

Fields that cannot be determined from the API response — direct versus
indirect, physiological versus overexpression, DOI — are written as
`"unresolved"` rather than inferred.

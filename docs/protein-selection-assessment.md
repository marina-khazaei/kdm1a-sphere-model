# Assessment of the protein selection methodology

**Date:** 26 November 2026
**Question:** the proximity analysis scores many of the 132 proteins as weakly
associated with KDM1A. Does that indicate a problem with the protein selection?

**Finding: no. The problem is the evaluation metric.** It fails on positive
controls, so it cannot be used to judge the protein list. Details and evidence
below.

All figures were computed from `KDM1A_compartment_master_table.csv` (813 rows)
and `KDM1A_132proteins_with_sphere_tier.csv` (132 rows). Nothing here is an
estimate.

---

## 1. The two things being compared are not the same thing

The selection used **interaction evidence**: BioGRID records, filtered on
method quality, literature support and localisation cross-checks.

The proximity score is **ProtGPS compartment-profile similarity**: a
sequence-based prediction of how likely a protein is to localise to each of 12
compartments, compared against the seed proteins' profiles.

These answer different questions.

| Evidence type | Captured by interaction evidence | Captured by ProtGPS similarity |
|---|---|---|
| Direct physical interaction | Yes — co-crystal, reconstituted complex | No |
| Co-complex membership | Yes — AP-MS, co-fractionation, co-purification | No |
| Spatial proximity in cells | Partly — proximity labelling (BioID) | Indirectly, as a prediction |
| Functional association | Yes — via literature screening | No |
| Pathway association | Yes | No |
| Predicted compartment propensity | No | **This is all it measures** |

A protein can be a documented, co-crystallised binding partner of KDM1A and
still score low on compartment-profile similarity. Those are not in conflict,
because the second does not measure the first.

## 2. The metric fails its own positive controls

The decisive test. The LSD1–CoREST–HDAC complex members are in the same
physical complex, with co-crystal and reconstituted-complex evidence. If
ProtGPS similarity tracked physical association, these should score high
against each other.

| Pair | ProtGPS cosine |
|---|---|
| HMG20B – PHF21A | 0.9949 |
| HDAC1 – RCOR1 | 0.8321 |
| HDAC1 – HDAC2 | 0.7737 |
| HDAC2 – RCOR1 | 0.5557 |
| HDAC1 – HMG20B | 0.2694 |
| HDAC1 – PHF21A | 0.2683 |
| HDAC2 – PHF21A | 0.0011 |
| HDAC2 – HMG20B | 0.0007 |
| PHF21A – RCOR1 | 0.0008 |
| **HMG20B – RCOR1** | **0.0001** |

**Median within-complex cosine: 0.2689. Six of ten pairs below 0.5; four below
0.1.**

HMG20B and RCOR1 are subunits of the same complex and appear together in
deposited structures. They score 0.0001 — orthogonal.

A metric that places co-crystallised complex members at zero similarity cannot
be used to argue that any other protein is too distant. **It has no
discriminative validity on this protein set.**

Across all 11 scored seed proteins: 45 pairs, median cosine 0.572, **40% below
0.5, and 12 of 45 below 0.1.**

## 3. Several compartment calls contradict UniProt

| Protein | ProtGPS top compartment | Score | UniProt location |
|---|---|---|---|
| RCOR3 | CELL_JUNCTION | 0.958 | Nucleus |
| RCOR1 | NUCLEOLUS | 0.269 | Nucleus |
| HDAC1 | P_BODY | 0.112 | Nucleus |
| GFI1 | CHROMOSOME | 0.078 | Nucleus |

RCOR3 is a nuclear corepressor assigned to a cell junction with 0.958
confidence. That is a confident wrong answer, not an uncertain one, and it is
a seed protein.

## 4. Low scores do not track weak evidence

If low similarity flagged genuinely peripheral proteins, low-scoring proteins
should have weaker experimental support. They do not.

| | cosine < 0.5 (n=68) | cosine ≥ 0.5 (n=32) |
|---|---|---|
| High-confidence evidence | **17** | 9 |
| Direct / complex evidence | 12% | 9% |
| Median distinct publications | 1 | 1 |
| Median interaction records | 1 | 1 |

The low-similarity group carries *more* high-confidence proteins and *more*
direct complex evidence. The score is independent of evidence strength.

## 5. Why the metric behaves this way here

The method compares each candidate against the seeds. That assumes the seeds
share a coherent compartment profile. They do not — the 11 scored seeds have
top compartments spread across P-body (5), chromosome (3), nucleolus (1),
cell junction (1), and one blank.

The original methodology already identified this. `00-protein-set.md` records
that an averaged seed signature was considered and **rejected**, because
averaging heterogeneous profiles produces a target that matches no real
protein. That reasoning was correct; what follows from it is that per-seed
similarity inherits the same heterogeneity. There is no single "KDM1A
compartment" in this representation to be near or far from.

This is a limitation of applying a compartment-propensity predictor to a
chromatin-associated complex whose members are all nuclear. The 12 ProtGPS
compartments do not resolve sub-nuclear chromatin context, so nuclear proteins
get assigned to whichever listed compartment fits best — which is often none
of them.

## 6. Where the real weaknesses are

The proximity score is not the problem. These are, and all are evidentiary
rather than computational:

1. **Evidence depth is thin for most of the set.** Median 1 distinct
   publication and 1 interaction record across the 132. 97 are Medium
   confidence, 30 High, 1 Low.
2. **Only 12 of 132 have direct/complex evidence.** 85 rest on proximity
   labelling and 49 on AP-MS — both of which indicate neighbourhood rather
   than binding. No protein has cross-linking MS evidence.
3. **The intermediate count after evidence filtering was never recorded.**
   The final selection rule is verified (≥1 measured binder, exact set
   equality), so this is a bookkeeping gap rather than a methodological one.
4. **Four proteins were never compartment-scored at all** — GCN1, RIGI, VARS1,
   and KDM1A itself are absent from the master table, so they bypassed Step 0.2
   entirely.
5. **Seed-count inconsistency.** The documentation says 12 seeds; the master
   table flags 11, with KDM1A absent. `KDM1A_seed_compartment_signature.csv`
   reports `n_seed_proteins_used = 12`. Reconcilable, but currently
   contradictory in writing.
6. **The documentation claims the seeds span six top compartments.** The master
   table shows four named compartments plus one blank across the 11 scored
   seeds. The claim should be corrected to match the file.

## 7. Recommendation

**Do not revise the protein list on the basis of proximity scores.** The metric
fails positive controls and is independent of evidence strength; revising a
list built from experimental evidence to satisfy it would substitute a weaker
signal for a stronger one.

What to do instead:

- **Retain the 132 as the model's output set.** The per-protein audit
  (`02-protein-evidence-audit.md`) supports retention of 127, reclassification
  of 1, and exclusion of none.
- **Reclassify CDKN1A** from Primary to Secondary, or document the direct
  evidence that justifies Primary. It is the only protein whose tier is not
  supported by its recorded evidence.
- **The selection rule is resolved** (≥1 measured binder). Only the
  intermediate stage count is missing, which is a bookkeeping gap.
- **Report ProtGPS results as an exploratory annotation, not a filter.** If
  compartment similarity is cited anywhere, the positive-control failure above
  must be cited alongside it.
- **If a spatial-proximity criterion is genuinely wanted**, use the proximity
  labelling evidence already collected (85 of 132 proteins have it) rather than
  a sequence-based compartment predictor. That is a direct measurement in
  cells, and it is already in the dataset.

### Requires your decision

| Item | Decision needed |
|---|---|
| CDKN1A tier | Reclassify to Secondary, or supply the direct-interaction evidence |
| Intermediate stage count | Not recoverable; the final rule is verified |
| GCN1, RIGI, VARS1 | Confirm these were intentionally included without compartment scoring |
| ProtGPS in the write-up | Confirm it is reported as exploratory, not as a selection filter |

Nothing in this assessment changes the model, the datasets, or any existing
result. No file has been modified.

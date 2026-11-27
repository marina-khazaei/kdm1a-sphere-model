# The 25 unresolved review flags

`manual_review_flag = True` marks a protein the curation pipeline referred for
a human decision and never received one. It is a bookkeeping marker, not a
quality judgement.

29 proteins carry it. Four are resolvable from recorded evidence (CHD4 and
TP53BP1 have curated categories; HSPA1A and HSPA1B are High confidence with
method evidence). **These 25 are not.**

---

## What evidence they have

| Protein | Tier | Method | Experimental system | Pubs | Records | Ligand data (b/n) |
|---|---|---|---|---|---|---|
| TAF1 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 675 / 35 |
| ACACA | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 483 / 141 |
| BCR | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 423 / 418 |
| EML4 | Primary | AP-MS | Co-fractionation | 1 | 1 | 56 / 0 |
| KIF5B | Primary | AP-MS | Co-fractionation | 1 | 1 | 47 / 23 |
| UTRN | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 43 / 2 |
| TET1 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 19 / 40 |
| HUWE1 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 7 / 0 |
| RANBP2 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 5 / 1 |
| FLNB | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 4 / 0 |
| DCTN1 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 3 / 0 |
| BIRC6 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 3 / 0 |
| SEC16A | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 2 / 0 |
| KMT2D | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 2 / 3 |
| MYCBP2 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 2 / 0 |
| AHNAK | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 2 / 0 |
| UBR4 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 2 / 0 |
| GCN1 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 2 / 1 |
| KMT2B | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 2 / 8 |
| UBR5 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 1 / 0 |
| EPS15 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 1 / 1 |
| LRBA | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 1 / 1 |
| DENND4C | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 1 / 0 |
| MED12 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 1 / 0 |
| CHD8 | Secondary | Proximity labeling | Proximity Label-MS | 1 | 1 | 1 / 0 |

## Why they cannot be resolved from the files

The pattern is uniform: **23 of 25 rest on a single Proximity Label-MS record
from a single publication.** The other two (EML4, KIF5B) rest on a single
co-fractionation record.

Three things follow, and none can be settled from the data on disk:

**1. Proximity labelling reports a radius, not a bond.** BioID biotinylates
proteins within roughly 10–20 nm of the bait. That volume contains genuine
complex members, transient visitors, and abundant bystanders, and the method
does not distinguish them. The source study says so itself (PMID 34709266):
it detects "a labelling-radius neighbourhood of tens of nanometres, which
includes indirect and bystander proteins, not exclusively direct binding
partners."

**2. One record means no replication.** With a single publication and a single
record there is no independent confirmation. A protein appearing once in one
BioID experiment could be a consistent neighbourhood member or a one-off.

**3. The source study found membership is not constant.** The same work
reported that only about **43%** of the LSD1 proximity interactome was
detected across all differentiation states. Presence in one condition does not
imply presence generally.

## What a literature read would settle

For each protein, the source publication's supplementary data should answer:

- **Was it detected by more than one bait?** The study used four
  CoREST-complex baits. Detection by several is much stronger than by one.
- **What was its enrichment over control?** Fold-change and SAINT or
  equivalent scores separate confident hits from threshold noise.
- **Was it reproducible across replicates and conditions?**
- **Is it a known frequent BioID background protein?** Large, abundant
  proteins recur across unrelated BioID experiments; several here — AHNAK,
  UBR4, UBR5, BIRC6, MYCBP2, HUWE1 — are of exactly that type.

Those four answers would move each protein to a firm category. They require
reading the paper and its supplementary tables, which is a scientific
judgement and is not something the pipeline can produce.

## Why none was removed

All 25 carry method-level experimental evidence and met the documented
inclusion criteria. The flag records an unfinished curation step, not a
failure to qualify.

Seven also carry substantial ligand training data and contribute real signal
to the model: **TAF1** (675 binders / 35 negatives), **ACACA** (483/141),
**BCR** (423/418), **EML4** (56/0), **KIF5B** (47/23), **UTRN** (43/2),
**TET1** (19/40). Removing them would delete evidenced, data-backed tasks on
the basis of incomplete paperwork.

## Priority if the reading is done

Work down by ligand data, since those proteins affect the model most: TAF1,
ACACA, BCR, EML4, KIF5B, UTRN, TET1. The remaining 18 have fewer than ten
training compounds each and contribute little either way.

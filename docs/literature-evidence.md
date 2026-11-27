# Curated literature evidence

Two hand-curated evidence files accompany the database extracts. They are the
highest-quality evidence in the project — every row carries a PMID, a DOI, the
method, the main result, and the authors' own stated limitations.

| File | Contents |
|---|---|
| `results/KDM1A_module_literature_evidence.csv` | 20 rows, **19 publications**, 24 genes, 1998–2022. Per-paper: method, structural / co-IP / AP-MS / proximity / XL-MS / chromatin-occupancy / microscopy flags, main result, paraphrased supporting passage, limitations, evidence classification |
| `results/KDM1A_spatial_neighbourhood_paper_evidence.csv` | 6 papers on spatial organisation, with flags for direct binding, same-complex, proximity radius, co-localisation, and shared chromatin occupancy |
| `results/KDM1A_final_evidence_categories_master.csv` | Final evidence category and justification per gene |

Three modules are covered: **LSD1–CoREST–HDAC** (5 papers), the **GFI1/GFI1B
repression module** (7), and the **NuRD-related module** (8).

## Coverage of the model's 132 proteins

**11 of the 132 have curated literature evidence**, and those have real depth:

| Protein | Papers | Example PMIDs |
|---|---|---|
| CHD4 | 9 | 9885572, 9790534, 9804427, 11102443 |
| HDAC1 | 8 | 11102443, 17707228, 9885572 |
| HDAC2 | 7 | 17707228, 9885572, 9804427 |
| KDM1A | 7 | 15620353, 16885027, 17707228, 29590629 |
| MTA1 | 5 | 9885572, 9804427, 11102443, 34231305 |
| MBD3 | 4 | 9804427, 11102443, 19703393, 36071278 |
| RBBP4 | 4 | 9804427, 11102443, 19703393, 36071278 |
| RCOR1 | 4 | 11171972, 16885027, 17707228, 30988160 |
| RBBP7 | 2 | 19703393, 36071278 |
| MBD2 | 1 | 36071278 |
| ZNF217 | 1 | 30988160 |

The remaining 121 rest on the database extract alone.

## Why this matters for reading the proximity-labelling evidence

85 of the 132 proteins are supported by proximity labelling. The curated file
records what that method does and does not show, in the words of the source
study (PMID 34709266, *Molecular Omics* 2022):

> proximity labelling detects a labelling-radius neighbourhood of tens of
> nanometres, which includes indirect and bystander proteins, not exclusively
> direct binding partners

That study produced a 302-protein network from four CoREST-complex baits and
recovered 16 of 18 known subunits — good recall — but its hits are
neighbourhood members, not demonstrated binders. Several of the proteins
carrying unresolved review flags in this project (CHD4, CHD8, KMT2B, KMT2D,
KDM2B) come from exactly that network.

The same study found only about 43% of the LSD1 proximity interactome was
constitutively detected across differentiation states, so membership is
context-dependent.

## Seven of the twelve seed proteins are not in the model

The seeds are the core complex: GFI1, GFI1B, HDAC1, HDAC2, HMG20A, HMG20B,
PHF21A, RCOR1, RCOR2, RCOR3, ZMYM2 and KDM1A.

| In the model (5) | Training data |
|---|---|
| HDAC1 | 8,065 binders / 2,911 negatives |
| KDM1A | 5,209 / 944 |
| HDAC2 | 3,573 / 1,271 |
| RCOR1 | 139 / 68 |
| RCOR3 | 4 / 1 |

| Not in the model (7) |
|---|
| GFI1, GFI1B, HMG20A, HMG20B, PHF21A, RCOR2, ZMYM2 |

**HMG20B, PHF21A and ZMYM2 are core CoREST subunits with direct structural
evidence, and the model does not score them.** The five that are modelled are
the five with substantial ligand data.

This is the clearest demonstration of a point made throughout this repository:
the 132 are KDM1A-associated proteins **that also had enough ligand data to
become a task**, not the best-evidenced partners. Proteins with co-crystal
structures but no measured ligands could not be included, while proteins with
a single proximity-labelling record and a handful of ligands could.

That is an unavoidable constraint of a ligand-based model, not an error. It
does mean the protein set should not be described as a confidence-ranked
partner list.

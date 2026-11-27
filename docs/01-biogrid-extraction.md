# Stage 1 — Pulling KDM1A interactors from BioGRID

The first data-gathering step. Everything downstream inherits whatever this
stage included or excluded, so it is documented here in more detail than its
size suggests.

Source script: `01_biogrid_extract.py` (Google Drive, KDM1A_compartment project
folder). Run on 22 July 2026.

---

## What it does

Queries the BioGRID REST API for human KDM1A physical interactions.

```
endpoint   https://webservice.thebiogrid.org/interactions/
geneList   KDM1A
taxId      9606                       (Homo sapiens)
searchNames                true
includeInteractors         true       (partners of KDM1A)
includeInteractorInteractions  false  (NOT partners-of-partners)
interSpeciesExcluded       true
selfInteractionsExcluded   true
includeEvidence            true
evidenceList               see below
```

Note `includeInteractorInteractions=false`: this pull is the **primary** sphere
only. The secondary sphere is a separate script (`02_biogrid_secondary_extract.py`).

An access key is required — free from the BioGRID webservice. It is read from
`--access-key` or the `BIOGRID_ACCESS_KEY` environment variable, and is not in
the code.

---

## The evidence tier scheme

The script does not treat all experimental evidence as equal. It assigns each
BioGRID Experimental System a tier, and records a caveat with every row.

| Tier | Systems | What it means |
|---|---|---|
| **1** — candidate direct, cellular binary | Two-hybrid, PCA, FRET | binary reporter assays; usually overexpressed fusion constructs, so expression level and possible bridging proteins must be checked in the original paper |
| **1b** — conditional | Cross-Linking-MS (XL-MS) | BioGRID's XL-MS covers both live-cell and in-vitro recombinant crosslinking; the specific PMID has to be read to know which |
| **2** — in vivo co-complex | Affinity Capture-MS | pulldown evidence. **Not** binary direct evidence on its own — a bridging protein cannot be excluded |
| **3** — in vitro / purified | Co-crystal Structure, Reconstituted Complex, Far Western, Protein-peptide | supporting evidence only; may never by itself establish contact in cells |

### The rule that governs the whole stage

**Every row is written with `Direct_interactor_with_KDM1A = "unresolved"`,
regardless of which system matched.** Nothing is auto-classified as a direct
interaction. BioGRID's own documentation states its interactions should not be
assumed direct, and this project's rule is that a human reads the PMID before
any true/false call is made.

Fields BioGRID does not supply — cell type, expression system, endogenous
versus overexpression, DOI — are written as `"unresolved"` rather than guessed.

This is the most defensible thing about the stage and should be said out loud
when presenting it: the pipeline distinguishes *evidence discovery* from
*evidence classification*, and does not let the database make the call.

---

## What the 22 July run actually did

The script's built-in default is nine evidence terms. **The recorded run used
an override with four**, passed via `--evidence-list`:

```
FRET, Cross-Linking-MS (XL-MS), Affinity Capture-MS, Co-crystal Structure
```

Result: **260 interaction records**, written to
`processed_data/biogrid_invitro_direct_candidates.csv`, with the untouched API
response preserved at `raw_data/biogrid/biogrid_raw_response.json`.

---

## An open issue in this run — read before trusting the 260

The run log contains this warning:

> The following requested evidence terms were NOT found in BioGRID's current
> evidence vocabulary and will return zero matches: `['FRET',
> 'Cross-Linking-MS (XL-MS)', 'Affinity Capture-MS', 'Co-crystal Structure']`

All four terms failed validation, and yet 260 records came back.

The cause is a **case mismatch**. BioGRID's evidence vocabulary, saved alongside
the run in `biogrid_evidence_codes_available.json`, is entirely lowercase:

```
affinity capture-ms, co-crystal structure, cross-linking-ms (xl-ms), fret, ...
```

The script compares the requested Title Case terms against that lowercase set
with a plain `in` test, which is case-sensitive. So the warning fires for any
correctly-spelled term typed in Title Case.

**Two possibilities, and they have different consequences:**

1. **The warning is spurious.** BioGRID's API is case-insensitive, the filter
   applied as intended, and the 260 records are correctly restricted to those
   four systems. The only fault is a noisy validator.
2. **The warning is real.** The API ignored the unmatched filter and returned
   *all* KDM1A interactions, in which case the 260 are unfiltered and the tier
   scheme above was never applied at pull time.

**How to settle it:** count the distinct values in the `Experimental_System`
column of `biogrid_invitro_direct_candidates.csv`.

```bash
python3 -c "
import csv, collections
r = csv.DictReader(open('biogrid_invitro_direct_candidates.csv'))
print(collections.Counter(x['Experimental_System'] for x in r))"
```

If only those four systems appear, possibility 1 holds and nothing needs
redoing. If systems such as `Two-hybrid`, `Co-fractionation` or
`Proximity Label-MS` appear, possibility 2 holds and the stage should be rerun
with lowercase terms.

**Either way the fix to the script is one line** — lowercase both sides of the
comparison in `validate_evidence_list()`, and lowercase the terms sent to the
API.

This is recorded rather than quietly repaired because a reproducibility
repository should show what was actually run, not a tidied version of it.

---

## Outputs

| File | Contents |
|---|---|
| `raw_data/biogrid/biogrid_raw_response.json` | the complete untouched API response (241 KB) |
| `raw_data/biogrid/biogrid_evidence_codes_available.json` | BioGRID's live vocabulary, fetched the same day |
| `processed_data/biogrid_invitro_direct_candidates.csv` | 260 rows, one per interaction record (174 KB) |
| `logs/01_biogrid_extract_20260722_042811.log` | the run log quoted above |

Saving the raw response and the vocabulary alongside the processed output is
what made the diagnosis above possible four months later. Worth keeping as a
habit.

---

## Where 260 goes next

260 interaction **records** is not 260 proteins — one partner can appear in
several records from different publications and systems. The counts that follow
in the pipeline are:

- 260 records from this pull
- merged with OpenCell, EBI Complex Portal and literature curation into
  `kdm1a_master_protein_level.csv` — **41 rows**, the hand-curated primary set
  with ProtGPS compartment scores attached
- separately, `02_biogrid_secondary_extract.py` plus IntAct, OpenCell, Barnes
  2022 BioID and Complex Portal produce **14,255** secondary candidate pairs
- the combined neighbourhood reaching compartment scoring is **813**

The step that produces 813 from these parts is **not yet documented** and is
the next thing to write. See `docs/open-questions.md`.

### A data-quality note

`kdm1a_master_protein_level.csv` contains a row for `fad(3-)` (CHEBI:57692),
the FAD cofactor, carried in from the EBI Complex Portal. Its compartment
columns read `not_applicable_non_protein_entity`. It is a chemical entity in a
protein table — harmless once known, confusing if not, and it should be
filtered before any protein count is taken from that file.

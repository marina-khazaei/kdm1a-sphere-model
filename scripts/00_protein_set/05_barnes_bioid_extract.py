#!/usr/bin/env python3
"""
05_barnes_bioid_extract.py

Extracts candidate secondary-sphere proteins from Barnes et al. 2022
(Molecular Omics 18(1):31-44, PMID 34709266, PRIDE PXD017344) -- a BioID
proximity-labeling study of the LSD1/CoREST complex (four baits: LSD1,
HDAC1, PHF21A, CoREST1), all expressed and BioID-labeled in HEK293T
cells (human).

HUMAN-CELL-ONLY BY DESIGN. This script deliberately extracts from a
single source table: the paper's Table T1 (ESI file s002.xlsx, sheet
"Proteins = 3 out 4 baits") -- 302 HEK293T proteins significantly
enriched vs. BirA*-NLS control for >=3 of the 4 baits. Everything here
comes from ONE cell system: human HEK293T.

Two other tables in the paper's ESI are intentionally NOT used here:
  - Table T2 (s003.xlsx, mouse ES-cell differentiation time course) --
    a MOUSE experiment, not human. Excluded entirely.
  - Table T3 (s004.xlsx, "ESCandHEKoverlapping") -- proteins confirmed in
    BOTH mouse ES cells AND HEK293T. Even though it reports results under
    human gene symbols, part of the underlying evidence for those rows
    came from the mouse system, so it's excluded to keep this a strictly
    human-cell-only dataset (per an explicit decision -- see below).
If cross-species-confirmed proteins are wanted later as a separate,
clearly-labeled addition, that's a different extraction, not this one.

Unlike the LLM/full-text pipelines elsewhere in this project, this source
needs NO retrieval or expression-status classification: the paper already
did the statistics (MaxQuant + Perseus, Student's t-test vs. BirA*-NLS
control, S0=2 stringency), and this script reads their own final, curated
result table directly from the paper's ESI.

RULE THIS SCRIPT ENFORCES, PER THIS PROJECT'S EVIDENCE STANDARDS
  BioID/proximity labeling is NEVER sufficient for a "direct contact"
  verdict, no matter how strong the statistical enrichment is -- this is
  the same rule applied to BioGRID/IntAct BioID records elsewhere in this
  project. Every row this script outputs is hardcoded
  direct_contact_eligible = "false". These proteins ARE valid candidates
  for the broader cellular/secondary-sphere interactome list, just never
  eligible to be promoted to "direct contact" on BioID evidence alone.

ISOFORM HANDLING (a real gap found and fixed during testing)
  A handful of gene symbols (ACACA, MGA, FLNA, ZMYND8 in this dataset)
  appear as more than one row in the source table -- distinct UniProt
  entries (isoforms), each independently tested and significant, and NOT
  always with the same bait pattern (e.g. MGA's two isoform entries were
  significant for two genuinely different 3-of-4 bait combinations). An
  earlier version of this script deduplicated by gene symbol alone and
  silently dropped the extra isoform rows. Fixed: dedup key is now
  (gene symbol, UniProt ID) together, so every distinct isoform entry is
  kept as its own row rather than merged or dropped. This means a gene
  symbol can legitimately appear more than once in the output.

INPUT (place this exact file, from the paper's ESI, here)
  raw_data/barnes_bioid/MO-018-D1MO00236H-s002.xlsx

OUTPUT
  processed_data/barnes_bioid_candidates.csv
  processed_data/barnes_bioid_summary.json
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import sys
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

try:
    import openpyxl
except ImportError:
    sys.exit("Missing dependency 'openpyxl'. Install with: pip3 install openpyxl")

PUBLICATION_PMID = "34709266"
DATABASE_SOURCE = "Barnes_2022_BioID"
PRIDE_ACCESSION = "PXD017344"
CELL_SYSTEM = "HEK293T (human)"

OUTPUT_COLUMNS = [
    "secondary_partner_gene", "secondary_partner_uniprot", "secondary_partner_protein_name",
    "cell_system", "source_table", "baits_significant", "n_baits_significant",
    "evidence_category", "direct_contact_eligible",
    "database_source", "publication_pmid", "pride_accession", "classification_reason",
]


def clean(x) -> str:
    return str(x).strip() if x is not None else ""


def extract_table_t1(path: Path) -> list[dict]:
    """Table T1: HEK293T proteins, >=3 of 4 baits significant. One row per distinct
    (gene, UniProt) entry in the source -- isoform-level entries are kept separately,
    never silently merged or dropped."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb["Proteins = 3 out 4 baits"]
    header = [clean(c) for c in next(ws.iter_rows(min_row=1, max_row=1, values_only=True))]
    idx = {h: i for i, h in enumerate(header) if h}

    rows = []
    skipped_no_id_at_all = 0
    no_gene_symbol_count = 0
    seen_keys = set()
    duplicate_key_count = 0
    for r in ws.iter_rows(min_row=2, values_only=True):
        gene = clean(r[idx["Gene.names"]])
        uniprot = clean(r[idx["Majority.protein.IDs"]]).split(";")[0]
        if not gene and not uniprot:
            # No usable identifier at all -- genuinely nothing to extract. Skip explicitly
            # (and count it) rather than writing a blank row.
            skipped_no_id_at_all += 1
            continue
        if not gene:
            # Real case found in this dataset (row with UniProt B4DLN1, significant across all
            # 4 baits -- the strongest hit in the table): no gene symbol assigned, only a UniProt
            # accession. NEVER silently drop this -- fall back to the UniProt ID as the identifier.
            no_gene_symbol_count += 1
            gene = f"UNNAMED_{uniprot}"
        gene = gene.split(";")[0]

        key = (gene.upper(), uniprot)
        if key in seen_keys:
            # True exact duplicate row (same gene AND same UniProt ID) -- not expected in this
            # source, but skip rather than write an identical duplicate row.
            duplicate_key_count += 1
            continue
        seen_keys.add(key)

        baits = []
        for bait_col, bait_name in [
            ("LSD1_significant", "LSD1"), ("HDAC1_significant", "HDAC1"),
            ("PHF21A_significant", "PHF21A"), ("CoREST1_significant", "CoREST1"),
        ]:
            if bait_col in idx and clean(r[idx[bait_col]]) == "+":
                baits.append(bait_name)

        rows.append({
            "secondary_partner_gene": gene,
            "secondary_partner_uniprot": uniprot,
            "secondary_partner_protein_name": clean(r[idx["Protein.names"]]),
            "cell_system": CELL_SYSTEM,
            "source_table": "T1_HEK293T_3of4baits",
            "baits_significant": "; ".join(baits),
            "n_baits_significant": len(baits),
        })

    log.info(f"Table T1 (HEK293T, human): {len(rows)} protein entries extracted from {path.name}")
    dupe_genes = {}
    for g, u in seen_keys:
        dupe_genes.setdefault(g, []).append(u)
    multi = {g: u for g, u in dupe_genes.items() if len(u) > 1}
    if multi:
        log.info(f"{len(multi)} gene symbol(s) appear as multiple distinct isoform/UniProt entries "
                  f"(kept as separate rows, not merged): {sorted(multi.keys())}")
    if no_gene_symbol_count:
        log.warning(
            f"{no_gene_symbol_count} row(s) had NO gene symbol in the source data (UniProt-only "
            f"identifier) -- kept, with secondary_partner_gene set to 'UNNAMED_<uniprot>'."
        )
    if skipped_no_id_at_all:
        log.warning(f"{skipped_no_id_at_all} row(s) had NO identifier at all -- skipped.")
    if duplicate_key_count:
        log.warning(f"{duplicate_key_count} exact-duplicate (gene, UniProt) row(s) skipped.")
    return rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input-dir", default="raw_data/barnes_bioid")
    p.add_argument("--output-dir", default="processed_data")
    p.add_argument("--overwrite", action="store_true")
    # parse_known_args (not parse_args): if this script is run via Jupyter/Colab's %run magic
    # or pasted directly into a cell instead of `!python3 ...`, sys.argv picks up the kernel
    # launcher's own flags (e.g. "-f /root/.../kernel-xxx.json"). Ignore anything unrecognized
    # rather than crashing on it.
    args, _unknown = p.parse_known_args()

    indir = Path(args.input_dir)
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    t1_path = indir / "MO-018-D1MO00236H-s002.xlsx"
    out_csv = outdir / "barnes_bioid_candidates.csv"
    summary_path = outdir / "barnes_bioid_summary.json"

    if not args.overwrite and out_csv.exists():
        log.error(f"{out_csv} already exists. Use --overwrite.")
        sys.exit(1)
    if not t1_path.exists():
        log.error(f"{t1_path} not found. Place the ESI file from the paper in {indir}/ first.")
        sys.exit(1)

    t1_rows = extract_table_t1(t1_path)

    all_rows = []
    for r in t1_rows:
        all_rows.append({
            **r,
            "evidence_category": "cellular_proximity_biod",
            "direct_contact_eligible": "false",
            "database_source": DATABASE_SOURCE,
            "publication_pmid": PUBLICATION_PMID,
            "pride_accession": PRIDE_ACCESSION,
            "classification_reason": (
                "BioID proximity labeling in HEK293T (human) cells -- statistically significant "
                "enrichment vs. BirA*-NLS control (Student's t-test, S0=2, >=3 of 4 baits) in the "
                "published, peer-reviewed analysis. Valid evidence of cellular proximity/co-complex "
                "association, but per this project's rules, proximity labeling is NEVER sufficient "
                "for a direct-contact verdict regardless of statistical strength."
            ),
        })

    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=OUTPUT_COLUMNS)
        w.writeheader()
        w.writerows(all_rows)
    log.info(f"Wrote {len(all_rows)} protein entries -> {out_csv}")

    bait_counts = {}
    for r in all_rows:
        bait_counts[r["n_baits_significant"]] = bait_counts.get(r["n_baits_significant"], 0) + 1

    summary = {
        "cell_system": CELL_SYSTEM,
        "publication_pmid": PUBLICATION_PMID,
        "pride_accession": PRIDE_ACCESSION,
        "source_table": "Table T1 (HEK293T, >=3 of 4 baits) only -- mouse ES-cell data excluded",
        "total_protein_entries": len(all_rows),
        "unique_gene_symbols": len({r["secondary_partner_gene"] for r in all_rows}),
        "n_baits_significant_breakdown": bait_counts,
        "all_direct_contact_eligible": all(r["direct_contact_eligible"] == "false" for r in all_rows),
        "note": (
            "Human-cell-only dataset (HEK293T). Mouse ES-cell data (Table T2) and the cross-species "
            "overlap table (Table T3) are excluded by design -- see script docstring. Every row is "
            "direct_contact_eligible=false by rule: BioID proximity labeling, no matter how "
            "statistically strong, is never promoted to direct contact in this project. A gene "
            "symbol may appear more than once if the source data lists multiple distinct UniProt "
            "isoform entries for it -- these are kept separate, not merged."
        ),
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    log.info(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

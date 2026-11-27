#!/usr/bin/env python3
"""
10_build_secondary_sphere_worklist.py

Merges every "still needs resolving" secondary-sphere candidate from all
five sources into ONE worklist -- the tracking sheet that drives the next
pipeline stage (retrieve full text -> LLM classify -> quote-verify ->
manual review) for whatever's unresolved.

SOURCES MERGED, AND WHAT'S INCLUDED/EXCLUDED FROM EACH
  BioGRID secondary   -- accepted + expression_review (pending) +
                         structural_review (pending) + unclassified_review.
                         SKIPPED: excluded_overexpression, excluded_proximity,
                         excluded_in_vitro, excluded_nonphysical,
                         kdm1a_return_edges (already-resolved buckets, no
                         PMID-level triage needed).
  IntAct secondary    -- intact_secondary_evidence.csv (the script's own
                         "accepted" bucket already mixes confirmed-endogenous
                         AND unresolved-pending-review rows together) +
                         unclassified_method_review.csv.
                         SKIPPED: excluded_overexpression, excluded_proximity,
                         excluded_in_vitro.
  OpenCell secondary  -- opencell_secondary_evidence.csv, in full. No
                         exclusion buckets exist for this source (its whole
                         methodology is fixed/endogenous by design -- see
                         03c_opencell_secondary_extract.py docstring).
  Barnes 2022 BioID   -- barnes_bioid_candidates.csv, in full. Same reason
                         as OpenCell -- no per-row exclusion buckets, the
                         paper's own statistics already did the filtering.
  Complex Portal      -- complex_portal_kdm1a_literature_complexes.csv, in
                         full (only 21 rows, all curator-asserted/human/
                         non-ML-predicted already). IMPORTANT: every
                         partner_gene in this file is ALREADY one of the 40
                         accepted primaries (HDAC1/HDAC2/RCOR1/RCOR2/RCOR3/
                         RBX1/CUL3/KBTBD4) -- this source adds supplementary
                         co-complex CONTEXT for existing primaries, not new
                         secondary candidates. Per Marina's own framing:
                         Complex Portal says these proteins share a complex,
                         NOT that every pair directly interacts -- so
                         Directness is always "Co-complex" for these rows,
                         never promoted higher.

WHAT'S POPULATED NOW VS. LATER
  Only columns the source data actually contains get filled in now
  (Primary_Protein, Secondary_Protein, PMID, Database_Source,
  Interaction_Method, Evidence_Category, Expression_System, Directness,
  Notes). Everything from the later pipeline stages -- PMCID, DOI, Title,
  Year, Journal, XML/PDF/Supplement availability, Chunk_IDs, LLM_Model,
  Confidence, Supporting_Quote, verification flags, manual review -- is
  left blank on purpose. Never fabricated or guessed.

Pipeline_Status set per source:
  BioGRID/IntAct rows  -> "Metadata Retrieved" (PMID + method known, no
                          full-text fetched yet -- this is the actual next
                          step, i.e. the 08-style retrieval pipeline).
  OpenCell/Barnes/
  Complex Portal rows  -> "Completed" (these are direct dataset/ESI
                          extractions or curator-asserted complex data, not
                          hundreds of individual papers needing per-PMID
                          full-text triage -- there's no further retrieval
                          step for them in this project's design). Flagged
                          here explicitly so Marina can override if she
                          disagrees with this default.

INPUT (all already on Drive from prior extraction runs -- nothing new needed)
  processed_data/biogrid_secondary_accepted.csv
  processed_data/biogrid_secondary_expression_review.tsv
  processed_data/biogrid_secondary_structural_review.tsv
  processed_data/biogrid_secondary_unclassified_review.tsv
  processed_data/intact_secondary_data/intact_secondary_evidence.csv
  processed_data/intact_secondary_data/unclassified_method_review.csv
  processed_data/opencell_secondary_evidence.csv
  processed_data/barnes_bioid_candidates.csv
  processed_data/complex_portal_kdm1a_literature_complexes.csv

OUTPUT
  processed_data/secondary_sphere_worklist.csv
  processed_data/secondary_sphere_worklist_summary.json
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import sys
from pathlib import Path
from typing import Any

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

WORKLIST_COLUMNS = [
    "Interaction_ID", "Primary_Protein", "Secondary_Protein", "PMID", "PMCID", "DOI",
    "Title", "Year", "Journal", "Database_Source", "Interaction_Method",
    "XML_Available", "PDF_Available", "Supplement_Available", "Retrieval_Source",
    "Parsing_Status", "Chunk_IDs", "Retrieved_Sections", "LLM_Model",
    "Evidence_Category", "Expression_System", "Directness", "Confidence",
    "Supporting_Chunk", "Supporting_Quote", "Quote_Verified", "Protein_Verified",
    "PMID_Verified", "Manual_Review", "Manual_Decision", "Reviewer", "Notes",
    "Pipeline_Status",
]

BLANK = ""


def read_rows(path: Path, delimiter: str = ",") -> list[dict]:
    if not path.exists():
        log.warning(f"Not found, skipping: {path}")
        return []
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def new_row(**kwargs) -> dict:
    row = {c: BLANK for c in WORKLIST_COLUMNS}
    row.update(kwargs)
    return row


def merge_biogrid_secondary(indir: Path, counter: list[int]) -> list[dict]:
    out = []
    files_and_status = [
        (indir / "biogrid_secondary_accepted.csv", ",", "accepted"),
        (indir / "biogrid_secondary_expression_review.tsv", "\t", "pending_review"),
        (indir / "biogrid_secondary_structural_review.tsv", "\t", "pending_structural_review"),
        (indir / "biogrid_secondary_unclassified_review.tsv", "\t", "unclassified"),
    ]
    for path, delim, bucket in files_and_status:
        rows = read_rows(path, delim)
        for r in rows:
            counter[0] += 1
            out.append(new_row(
                Interaction_ID=f"BIOGRID_SEC_{counter[0]:06d}",
                Primary_Protein=r.get("connected_through_primary_gene", ""),
                Secondary_Protein=r.get("secondary_partner_gene", ""),
                PMID=r.get("publication_pmid", ""),
                DOI=r.get("publication_doi", ""),
                Database_Source="BioGRID",
                Interaction_Method=r.get("experimental_system", ""),
                Evidence_Category=r.get("evidence_category", ""),
                Expression_System=r.get("expression_status", ""),
                Directness="Direct_candidate_pending_review" if bucket == "pending_structural_review"
                           else "Co-complex",
                Notes=f"biogrid_bucket={bucket}; already_in_primary_sphere="
                      f"{r.get('already_in_primary_sphere', '')}; {r.get('notes', '')}".strip("; "),
                Pipeline_Status="Metadata Retrieved",
            ))
        log.info(f"BioGRID secondary [{bucket}]: {len(rows)} rows merged from {path.name}")
    return out


def merge_intact_secondary(indir: Path, counter: list[int]) -> list[dict]:
    out = []
    files_and_status = [
        (indir / "intact_secondary_data" / "intact_secondary_evidence.csv", ",", "accepted_or_pending"),
        (indir / "intact_secondary_data" / "unclassified_method_review.csv", ",", "unclassified"),
    ]
    for path, delim, bucket in files_and_status:
        rows = read_rows(path, delim)
        for r in rows:
            counter[0] += 1
            out.append(new_row(
                Interaction_ID=f"INTACT_SEC_{counter[0]:06d}",
                Primary_Protein=r.get("connected_through_primary_gene", ""),
                Secondary_Protein=r.get("secondary_partner_gene", ""),
                PMID=r.get("publication_pmid", ""),
                Database_Source="IntAct",
                Interaction_Method=r.get("experimental_method", ""),
                Evidence_Category=r.get("evidence_category", ""),
                Expression_System=r.get("expression_status", ""),
                Directness="Direct_candidate_pending_review"
                           if r.get("evidence_category") == "structural_contact_candidate"
                           else "Co-complex",
                Notes=f"intact_bucket={bucket}; already_in_primary_sphere="
                      f"{r.get('already_in_primary_sphere', '')}; {r.get('notes', '')}".strip("; "),
                Pipeline_Status="Metadata Retrieved",
            ))
        log.info(f"IntAct secondary [{bucket}]: {len(rows)} rows merged from {path.name}")
    return out


def merge_opencell_secondary(indir: Path, counter: list[int]) -> list[dict]:
    path = indir / "opencell_secondary_evidence.csv"
    rows = read_rows(path)
    out = []
    for r in rows:
        counter[0] += 1
        out.append(new_row(
            Interaction_ID=f"OPENCELL_SEC_{counter[0]:06d}",
            Primary_Protein=r.get("connected_through_primary_gene", ""),
            Secondary_Protein=r.get("secondary_partner_gene", ""),
            Database_Source="OpenCell",
            Interaction_Method=r.get("type_of_evidence_experiment", ""),
            Evidence_Category=r.get("evidence_category", ""),
            Expression_System=r.get("endogenous_or_overexpression", ""),
            Directness="Co-complex",
            Notes=f"already_in_primary_sphere={r.get('already_in_primary_sphere', '')}; "
                  f"interaction_score={r.get('interaction_score', '')} "
                  f"({r.get('interaction_score_type', '')})".strip("; "),
            Pipeline_Status="Completed",
        ))
    log.info(f"OpenCell secondary: {len(rows)} rows merged from {path.name}")
    return out


def merge_barnes(indir: Path, counter: list[int]) -> list[dict]:
    path = indir / "barnes_bioid_candidates.csv"
    rows = read_rows(path)
    out = []
    for r in rows:
        counter[0] += 1
        out.append(new_row(
            Interaction_ID=f"BARNES_{counter[0]:06d}",
            Primary_Protein=r.get("baits_significant", ""),  # can be multiple baits
            Secondary_Protein=r.get("secondary_partner_gene", ""),
            PMID=r.get("publication_pmid", ""),
            Database_Source="Barnes_2022_BioID",
            Interaction_Method="BioID proximity labeling",
            Evidence_Category=r.get("evidence_category", ""),
            Expression_System="endogenous_locus_tagged_bait (HEK293T)",
            Directness="Co-complex",  # BioID is categorically never direct-contact eligible
            Notes=f"n_baits_significant={r.get('n_baits_significant', '')}; "
                  f"pride_accession={r.get('pride_accession', '')}".strip("; "),
            Pipeline_Status="Completed",
        ))
    log.info(f"Barnes BioID: {len(rows)} rows merged from {path.name}")
    return out


def merge_complex_portal(indir: Path, counter: list[int]) -> list[dict]:
    path = indir / "complex_portal_kdm1a_literature_complexes.csv"
    rows = read_rows(path)
    out = []
    for r in rows:
        counter[0] += 1
        out.append(new_row(
            Interaction_ID=f"COMPLEXPORTAL_{counter[0]:06d}",
            Primary_Protein="KDM1A",
            Secondary_Protein=r.get("partner_gene", ""),
            PMID=r.get("pmid_citations", ""),  # may contain multiple PMIDs, semicolon-separated
            Database_Source="EBI Complex Portal",
            Interaction_Method=r.get("type_of_evidence_experiment", ""),
            Evidence_Category=r.get("evidence_category", ""),
            Expression_System="not_applicable_curated_complex_membership",
            Directness="Co-complex",  # never promoted -- co-membership is not pairwise direct evidence
            Notes=f"complex_name={r.get('complex_name', '')}; complex_ac={r.get('complex_ac', '')}; "
                  f"NOTE: this partner is very likely already one of the 40 accepted primaries -- "
                  f"Complex Portal supplies co-complex CONTEXT here, not a new secondary candidate. "
                  f"{r.get('notes_and_limitations', '')}".strip("; "),
            Pipeline_Status="Completed",
        ))
    log.info(f"Complex Portal: {len(rows)} rows merged from {path.name}")
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input-dir", default="processed_data")
    p.add_argument("--output-dir", default="processed_data")
    p.add_argument("--overwrite", action="store_true")
    args, _unknown = p.parse_known_args()

    indir = Path(args.input_dir)
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    out_csv = outdir / "secondary_sphere_worklist.csv"
    summary_path = outdir / "secondary_sphere_worklist_summary.json"
    if not args.overwrite and out_csv.exists():
        log.error(f"{out_csv} already exists. Use --overwrite.")
        sys.exit(1)

    counter = [0]  # shared global counter isn't needed per-source since each has its own prefix,
                    # but keep a single mutable counter object per source call for simplicity
    all_rows = []
    per_source_counts = {}

    for name, fn in [
        ("BioGRID_secondary", merge_biogrid_secondary),
        ("IntAct_secondary", merge_intact_secondary),
        ("OpenCell_secondary", merge_opencell_secondary),
        ("Barnes_BioID", merge_barnes),
        ("Complex_Portal", merge_complex_portal),
    ]:
        counter[0] = 0  # reset per source so IDs are BIOGRID_SEC_000001, INTACT_SEC_000001, etc.
        rows = fn(indir, counter)
        per_source_counts[name] = len(rows)
        all_rows.extend(rows)

    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=WORKLIST_COLUMNS)
        w.writeheader()
        w.writerows(all_rows)
    log.info(f"Wrote {len(all_rows)} total rows -> {out_csv}")

    unique_secondary_proteins = {r["Secondary_Protein"] for r in all_rows if r["Secondary_Protein"]}
    unique_pmids = {p.strip() for r in all_rows for p in r["PMID"].split(";") if p.strip()}

    summary = {
        "total_rows": len(all_rows),
        "rows_per_source": per_source_counts,
        "unique_secondary_proteins": len(unique_secondary_proteins),
        "unique_pmids_referenced": len(unique_pmids),
        "excluded_from_merge": (
            "biogrid_secondary_excluded_overexpression/proximity/in_vitro/nonphysical, "
            "biogrid_secondary_kdm1a_return_edges, "
            "intact_secondary_data/excluded_overexpression/proximity/in_vitro.csv -- "
            "these are already-resolved 'excluded' buckets that don't need PMID-level "
            "literature triage, per your instruction."
        ),
        "important_caveat_complex_portal": (
            "All 21 Complex Portal rows have Secondary_Protein values that are ALREADY among "
            "the 40 accepted primaries (HDAC1, HDAC2, RCOR1, RCOR2, RCOR3, RBX1, CUL3, KBTBD4). "
            "This source adds co-complex CONTEXT, not new secondary-sphere candidates."
        ),
        "pipeline_status_defaults": (
            "BioGRID/IntAct rows = 'Metadata Retrieved' (need the retrieval->LLM->verify pipeline "
            "next). OpenCell/Barnes/Complex Portal rows = 'Completed' (dataset/ESI/curator-level "
            "extractions, not per-paper literature triage) -- override in the sheet if you "
            "disagree with treating any of these as done.",
        ),
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    log.info(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

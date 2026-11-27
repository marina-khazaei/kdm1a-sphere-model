#!/usr/bin/env python3
"""
11_build_unresolved_pipeline_queue.py

Takes secondary_sphere_worklist.csv (output of 10_build_secondary_sphere_worklist.py)
and produces TWO things:

  1. secondary_sphere_worklist_deduped.csv -- the full master database, every
     source kept (BioGRID, IntAct, OpenCell, Barnes BioID, Complex Portal),
     with cross-source duplicate (Primary_Protein, Secondary_Protein, PMID)
     triples collapsed into one row instead of appearing twice.

  2. unresolved_pipeline_queue.csv -- ONLY the rows that still need the
     retrieve -> Docling -> RAG -> LLM -> verification pipeline run against
     them. Per your instruction:
       - BioGRID and IntAct rows: ALWAYS included here. This is the actual
         reason this pipeline exists -- experimental details (expression
         system, method specifics) have to be extracted from the literature
         for these two sources.
       - Complex Portal rows: EXCLUDED by default (curator-asserted complex
         membership is already-resolved evidence, not something that needs
         full-text extraction) -- UNLESS the row is genuinely incomplete:
         no linked PMID at all, or the literature citation could not be
         retrieved (PMID field is blank or exactly "none_found_manual_review",
         the literal sentinel value 05d_complex_portal_extract.py writes when
         Complex Portal's own crossReferences field had no pubmed entry).
         Those incomplete rows DO go in the queue, tagged
         Pipeline_Status="Needs Manual Review" (not the same as "Metadata
         Retrieved" -- there's no PMID to retrieve against, so the next step
         is a human decision, not automated retrieval).
       - OpenCell and Barnes BioID rows: EXCLUDED. These are already-analyzed
         dataset/ESI extractions (Pipeline_Status="Completed" from script 10),
         not per-paper literature evidence -- nothing for this pipeline to do.

DEDUP LOGIC
  Rows are merged when they share the exact same
  (Primary_Protein, Secondary_Protein, PMID) with a NON-BLANK PMID -- this
  happens when BioGRID and IntAct both cite the identical paper for the
  identical pair, which would otherwise mean fetching/classifying the same
  PMID twice for no reason. Merged rows combine Database_Source (e.g.
  "BioGRID; IntAct"), Interaction_Method, and Evidence_Category as
  semicolon-joined lists so nothing from either source is lost, and keep
  both original Interaction_IDs in Notes for traceability. Rows with a
  BLANK PMID (e.g. every OpenCell row -- OpenCell is dataset-level, not
  per-paper) are NEVER deduped against each other this way, since a shared
  blank PMID doesn't mean they're the same evidence.

INPUT
  processed_data/secondary_sphere_worklist.csv

OUTPUT
  processed_data/secondary_sphere_worklist_deduped.csv
  processed_data/unresolved_pipeline_queue.csv
  processed_data/unresolved_pipeline_queue_summary.json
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

# Same column list 10_build_secondary_sphere_worklist.py writes -- read/write this schema
# consistently rather than re-deriving it.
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

COMPLEX_PORTAL_INCOMPLETE_PMID_SENTINELS = {"", "none_found_manual_review"}
# Directness values ranked so a merge keeps the stronger/more-actionable one rather than
# silently picking whichever row happened to come first.
DIRECTNESS_RANK = {"Direct_candidate_pending_review": 0, "Co-complex": 1}


def semicolon_union(values: list[str]) -> str:
    seen = []
    for v in values:
        for part in str(v).split(";"):
            part = part.strip()
            if part and part not in seen:
                seen.append(part)
    return "; ".join(seen)


def dedup_key(row: dict) -> tuple | None:
    pmid = (row.get("PMID") or "").strip()
    if not pmid:
        return None  # never dedup blank-PMID rows against each other
    return (row.get("Primary_Protein", "").strip().upper(),
            row.get("Secondary_Protein", "").strip().upper(),
            pmid)


def merge_rows(rows: list[dict]) -> dict:
    if len(rows) == 1:
        return rows[0]
    base = dict(rows[0])
    base["Interaction_ID"] = "; ".join(r["Interaction_ID"] for r in rows)
    base["Database_Source"] = semicolon_union([r["Database_Source"] for r in rows])
    base["Interaction_Method"] = semicolon_union([r["Interaction_Method"] for r in rows])
    base["Evidence_Category"] = semicolon_union([r["Evidence_Category"] for r in rows])
    base["Expression_System"] = semicolon_union([r["Expression_System"] for r in rows])
    base["Directness"] = min((r["Directness"] for r in rows),
                              key=lambda d: DIRECTNESS_RANK.get(d, 99))
    # Pipeline_Status: if ANY merged row still needs the pipeline, the merged row does too.
    statuses = {r["Pipeline_Status"] for r in rows}
    base["Pipeline_Status"] = "Metadata Retrieved" if "Metadata Retrieved" in statuses else \
                               ("Needs Manual Review" if "Needs Manual Review" in statuses else "Completed")
    base["Notes"] = semicolon_union(
        [f"MERGED from {len(rows)} source rows: " + ", ".join(r["Interaction_ID"] for r in rows)] +
        [r["Notes"] for r in rows]
    )
    return base


def determine_final_pipeline_status(row: dict) -> str:
    sources = {s.strip() for s in row["Database_Source"].split(";") if s.strip()}
    if any(s in ("BioGRID", "IntAct") for s in sources):
        return "Metadata Retrieved"
    if any(s == "EBI Complex Portal" for s in sources):
        pmid = (row.get("PMID") or "").strip()
        if pmid in COMPLEX_PORTAL_INCOMPLETE_PMID_SENTINELS:
            return "Needs Manual Review"
        return "Completed"
    # OpenCell / Barnes_2022_BioID -- already resolved, nothing for this pipeline to do.
    return "Completed"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", default="processed_data/secondary_sphere_worklist.csv")
    p.add_argument("--output-dir", default="processed_data")
    p.add_argument("--overwrite", action="store_true")
    args, _unknown = p.parse_known_args()

    infile = Path(args.input)
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    deduped_path = outdir / "secondary_sphere_worklist_deduped.csv"
    queue_path = outdir / "unresolved_pipeline_queue.csv"
    summary_path = outdir / "unresolved_pipeline_queue_summary.json"

    if not args.overwrite:
        existing = [p for p in (deduped_path, queue_path) if p.exists()]
        if existing:
            log.error(f"Already exists: {existing}. Use --overwrite.")
            sys.exit(1)

    if not infile.exists():
        log.error(f"{infile} not found. Run 10_build_secondary_sphere_worklist.py first.")
        sys.exit(1)

    with open(infile, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    log.info(f"Loaded {len(rows)} rows from {infile}")

    # Recompute the correct final Pipeline_Status BEFORE dedup, so the dedup merge logic
    # (which trusts Pipeline_Status to decide the merged status) sees accurate values --
    # including the new Complex Portal "Needs Manual Review" case script 10 didn't know about.
    for r in rows:
        r["Pipeline_Status"] = determine_final_pipeline_status(r)

    groups: dict[tuple, list[dict]] = {}
    unique_rows: list[dict] = []
    for r in rows:
        key = dedup_key(r)
        if key is None:
            unique_rows.append(r)
            continue
        groups.setdefault(key, []).append(r)

    deduped_rows = list(unique_rows)
    n_merged_away = 0
    for key, group in groups.items():
        merged = merge_rows(group)
        deduped_rows.append(merged)
        if len(group) > 1:
            n_merged_away += len(group) - 1

    with open(deduped_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=WORKLIST_COLUMNS)
        w.writeheader()
        w.writerows(deduped_rows)
    log.info(f"Wrote {len(deduped_rows)} deduped rows ({n_merged_away} rows merged away as "
              f"cross-source duplicates) -> {deduped_path}")

    queue_rows = [r for r in deduped_rows if r["Pipeline_Status"] != "Completed"]
    with open(queue_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=WORKLIST_COLUMNS)
        w.writeheader()
        w.writerows(queue_rows)
    log.info(f"Wrote {len(queue_rows)} rows needing the pipeline -> {queue_path}")

    status_counts: dict[str, int] = {}
    for r in deduped_rows:
        status_counts[r["Pipeline_Status"]] = status_counts.get(r["Pipeline_Status"], 0) + 1

    queue_by_source: dict[str, int] = {}
    for r in queue_rows:
        for s in {x.strip() for x in r["Database_Source"].split(";") if x.strip()}:
            queue_by_source[s] = queue_by_source.get(s, 0) + 1

    summary = {
        "input_rows": len(rows),
        "deduped_rows": len(deduped_rows),
        "rows_merged_away_as_duplicates": n_merged_away,
        "pipeline_status_breakdown_after_dedup": status_counts,
        "unresolved_pipeline_queue_rows": len(queue_rows),
        "unresolved_queue_rows_by_source": queue_by_source,
        "note": (
            "unresolved_pipeline_queue.csv = only rows still needing retrieve->Docling->RAG->"
            "LLM->verification. BioGRID/IntAct rows are always in the queue (that's the whole "
            "point of this pipeline -- experimental details must come from the literature). "
            "Complex Portal rows are in the queue ONLY if genuinely incomplete (no linked PMID, "
            "or PMID='none_found_manual_review') -- otherwise Complex Portal stays "
            "Pipeline_Status=Completed in the master file, since curator-asserted complex "
            "membership doesn't need full-text extraction. OpenCell and Barnes BioID rows are "
            "never in the queue -- already-resolved dataset/ESI extractions."
        ),
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    log.info(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

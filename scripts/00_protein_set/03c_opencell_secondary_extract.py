#!/usr/bin/env python3
"""
03c_opencell_secondary_extract.py

SECONDARY SPHERE, OpenCell only. One-hop expansion from every accepted
primary KDM1A protein to its own OpenCell interaction partners.

WHY THIS IS DIFFERENT FROM 02_biogrid_secondary_extract.py / 04_intact_secondary_extract.py
  BioGRID and IntAct are live REST APIs -- the secondary scripts query them
  fresh for each primary protein. OpenCell has no API; 03_opencell_extract.py
  already works off ONE downloaded table (the paper's official called-
  interaction table, Cho et al. 2022 Science Supplementary Table 4) that
  contains EVERY OpenCell bait's interactions, not just KDM1A's. So this
  script does not re-download anything -- it re-filters that SAME table
  (already sitting in raw_data/opencell/OpenCell_Supplementary_Table_4.xlsx
  from the primary run) for rows involving any of the 40 accepted primary
  proteins, instead of just KDM1A.

EVIDENCE TYPE IS FIXED, UNLIKE BIOGRID/INTACT
  OpenCell's whole dataset uses ONE experimental method throughout:
  endogenous-locus CRISPR-split-mNeonGreen tagging + IP-MS in HEK293T cells.
  There's no per-row expression-system ambiguity to resolve the way there is
  for BioGRID/IntAct (which mix many methods and many papers) -- every row
  gets the same evidence_category/expression_status the primary script uses.
  Per this project's direct-contact rule, this is still co-complex/
  association evidence only -- direct_contact_demonstrated is hardcoded
  "false" for every row, never inferred from co-IP alone.

KDM1A-RETURN EDGES
  Rows where a primary protein's OpenCell record points back to KDM1A
  itself are NOT added as new secondary candidates (KDM1A is already the
  root of the whole project) -- they're written to a separate audit file
  instead of being silently dropped, matching the BioGRID/IntAct secondary
  scripts' convention.

PRIMARY-PRIMARY EDGES
  If two accepted primary proteins interact with each other in OpenCell,
  that edge is recorded (already_in_primary_sphere=true), not discarded.

INPUT
  raw_data/opencell/OpenCell_Supplementary_Table_4.xlsx
      Same file 03_opencell_extract.py already used -- not re-downloaded.
  final_output/kdm1a_master_protein_level.csv
      Uses "Protein name" and "Uniprot ID" columns (the 40 accepted primaries).

OUTPUT (all under processed_data/)
  opencell_secondary_evidence.csv
  opencell_secondary_kdm1a_return_edges.tsv
  opencell_secondary_summary.json
  logs/03c_opencell_secondary_extract_<timestamp>.log

DEPENDENCIES
  pip3 install pandas openpyxl
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import re
import sys
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

try:
    import pandas as pd
except ImportError:
    sys.exit("Missing dependency 'pandas'. Install with:\n    python3 -m pip install pandas")

BASE_DIR = Path(".")  # run from inside KDM1A_compartment/
MASTER_CSV = BASE_DIR / "final_output" / "kdm1a_master_protein_level.csv"
DEFAULT_OPENCELL_TABLE = BASE_DIR / "raw_data" / "opencell" / "OpenCell_Supplementary_Table_4.xlsx"
PROCESSED_DIR = BASE_DIR / "processed_data"
LOG_DIR = BASE_DIR / "logs"

NON_PROTEIN_ROWS = {"fad(3-)"}
KDM1A_RAW_IDENTIFIERS = ["KDM1A", "LSD1", "AOF2", "BHC110", "KIAA0601", "O60341", "ENSG00000004487"]

DATABASE_SOURCE = "OpenCell"
TYPE_OF_EVIDENCE_EXPERIMENT = "Endogenous-locus CRISPR tagging with IP-MS"
EVIDENCE_CATEGORY = "endogenous_co_complex_association"
CELL_LINE = "HEK293T"
ENDOGENOUS_OR_OVEREXPRESSION = "endogenous_locus_tagged_bait"
DIRECT_CONTACT_DEMONSTRATED = "false"

# Same column-alias detection as 03_opencell_extract.py -- ported directly so this script
# is robust to the same column-naming variability, not re-guessed.
COLUMN_ALIASES: Dict[str, List[str]] = {
    "bait_gene": [
        "baitgene", "bait", "targetgene", "target", "targetgenename",
        "baitgenename", "genesymbolbait", "targetsymbol", "targetname",
    ],
    "prey_gene": [
        "preygene", "prey", "interactorgene", "interactor",
        "preygenename", "interactorgenename", "genesymbolprey",
        "interactorsymbol", "interactorname",
    ],
    "bait_protein": ["baitprotein", "baitproteinname", "targetprotein", "targetproteinname"],
    "prey_protein": ["preyprotein", "preyproteinname", "interactorprotein", "interactorproteinname"],
    "bait_uniprot": ["baituniprot", "targetuniprot", "baituniprotid", "targetuniprotid",
                      "baitaccession", "targetaccession"],
    "prey_uniprot": ["preyuniprot", "interactoruniprot", "preyuniprotid",
                      "interactoruniprotid", "preyaccession", "interactoraccession"],
    "interaction_score": ["interactionstoichiometry", "abundancestoichiometry", "enrichment",
                           "foldenrichment", "log2enrichment", "score", "interactionscore"],
    "significance_flag": ["significant", "ishit", "hit", "called", "interactioncalled",
                           "isinteraction", "accepted"],
}
REQUIRED_CANONICAL_FIELDS = ["bait_gene", "prey_gene"]
RAW_FILE_ROW_THRESHOLD = 300_000

EVIDENCE_COLUMNS = [
    "connected_through_primary_gene", "connected_through_primary_uniprot",
    "secondary_partner_gene", "secondary_partner_protein", "secondary_partner_uniprot",
    "already_in_primary_sphere", "database_source", "type_of_evidence_experiment",
    "evidence_category", "cell_line", "endogenous_or_overexpression",
    "interaction_score", "interaction_score_type",
    "direct_contact_demonstrated", "evidence_explanation", "notes",
]
KDM1A_RETURN_COLUMNS = [
    "connected_through_primary_gene", "connected_through_primary_uniprot",
    "notes",
]


def setup_logging() -> logging.Logger:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_path = LOG_DIR / f"03c_opencell_secondary_extract_{timestamp}.log"

    logger = logging.getLogger("opencell_secondary")
    logger.setLevel(logging.DEBUG)
    logger.handlers.clear()

    fh = logging.FileHandler(log_path)
    fh.setLevel(logging.DEBUG)
    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh.setFormatter(fmt)
    ch.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(ch)

    logger.info(f"Logging to {log_path}")
    return logger


def normalize_colname(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(name).strip().lower())


def normalize_identifier(value) -> str:
    if value is None:
        return ""
    return re.sub(r"[^A-Z0-9]", "", str(value).strip().upper())


def try_detect_columns(columns: List[str]) -> Dict[str, Optional[str]]:
    normalized_map: Dict[str, str] = {}
    for c in columns:
        normalized_map.setdefault(normalize_colname(c), c)

    mapping: Dict[str, Optional[str]] = {}
    for canonical, aliases in COLUMN_ALIASES.items():
        found = None
        for alias in aliases:
            if alias in normalized_map:
                found = normalized_map[alias]
                break
        mapping[canonical] = found
    return mapping


def detect_columns(columns: List[str], logger: logging.Logger) -> Dict[str, Optional[str]]:
    mapping = try_detect_columns(columns)
    logger.info("Input columns: " + ", ".join(columns))
    logger.info("Proposed column mapping:")
    for canonical, actual in mapping.items():
        logger.info(f"  {canonical:20s} -> {actual}")

    missing_required = [f for f in REQUIRED_CANONICAL_FIELDS if mapping.get(f) is None]
    if missing_required:
        logger.error(
            f"Could not identify required column(s): {missing_required}. "
            f"Full column list: {list(columns)}. Update COLUMN_ALIASES in this "
            f"script with the real column name(s) and re-run. Refusing to guess."
        )
        sys.exit(1)
    return mapping


def select_sheet(xls: pd.ExcelFile, requested_sheet: Optional[str], logger: logging.Logger) -> str:
    if requested_sheet:
        if requested_sheet not in xls.sheet_names:
            logger.error(f"Requested sheet '{requested_sheet}' not found. Available: {xls.sheet_names}")
            sys.exit(1)
        return requested_sheet

    candidates = []
    for sheet in xls.sheet_names:
        try:
            preview = pd.read_excel(xls, sheet_name=sheet, nrows=5)
        except Exception:
            continue
        mapping = try_detect_columns(list(preview.columns))
        if mapping.get("bait_gene") and mapping.get("prey_gene"):
            candidates.append(sheet)

    if len(candidates) == 1:
        logger.info(f"Auto-selected sheet '{candidates[0]}' (bait/prey columns detected).")
        return candidates[0]
    if len(candidates) == 0:
        logger.error(
            "Could not auto-identify a sheet with bait/prey interaction columns. "
            f"Available sheets: {xls.sheet_names}. Re-run with --sheet <name>."
        )
        sys.exit(1)
    logger.error(f"Multiple candidate sheets detected: {candidates}. Re-run with --sheet <name>.")
    sys.exit(1)


def load_opencell_table(path: Path, sheet_arg: Optional[str], logger: logging.Logger) -> pd.DataFrame:
    if not path.exists():
        logger.error(f"OpenCell table not found: {path}. This should be the same file "
                      f"03_opencell_extract.py already used -- check raw_data/opencell/.")
        sys.exit(1)
    logger.info(f"Loading OpenCell table: {path} ({path.stat().st_size:,} bytes)")
    xls = pd.ExcelFile(path)
    logger.info(f"Workbook sheets: {xls.sheet_names}")
    sheet = select_sheet(xls, sheet_arg, logger)
    df = pd.read_excel(xls, sheet_name=sheet, dtype=str, keep_default_na=False)
    logger.info(f"Loaded {len(df)} rows, {len(df.columns)} columns from sheet '{sheet}'.")
    if len(df) > RAW_FILE_ROW_THRESHOLD:
        logger.warning(f"{len(df)} rows is unusually large for a curated called-interaction "
                        f"table -- double check this is the right sheet/file.")
    return df


def load_primary_proteins(logger: logging.Logger) -> List[Dict[str, str]]:
    if not MASTER_CSV.exists():
        logger.error(f"Master sheet not found at {MASTER_CSV}.")
        sys.exit(1)
    with open(MASTER_CSV, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    primaries = []
    for r in rows:
        gene = (r.get("Protein name") or "").strip()
        uid = (r.get("Uniprot ID") or "").strip()
        if not gene or gene in NON_PROTEIN_ROWS:
            continue
        primaries.append({"gene": gene, "uniprot": uid})
    logger.info(f"Loaded {len(primaries)} primary proteins from {MASTER_CSV}")
    return primaries


def pick_score(row: dict, col_map: Dict[str, Optional[str]]) -> Tuple[str, str]:
    col = col_map.get("interaction_score")
    if col:
        return row.get(col, ""), col
    return "", ""


def main() -> None:
    parser = argparse.ArgumentParser(
        description="One-hop OpenCell expansion from the 40 accepted primary proteins."
    )
    parser.add_argument("--input", type=str, default=str(DEFAULT_OPENCELL_TABLE),
                         help=f"Path to the OpenCell called-interaction table. "
                              f"Default: {DEFAULT_OPENCELL_TABLE} (same file 03 already used).")
    parser.add_argument("--sheet", type=str, default=None)
    args = parser.parse_args()

    logger = setup_logging()
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    primaries = load_primary_proteins(logger)
    primary_gene_set = {p["gene"].upper() for p in primaries}
    primary_uniprot_by_gene = {p["gene"].upper(): p["uniprot"] for p in primaries}
    kdm1a_identifiers_normalized = {normalize_identifier(x) for x in KDM1A_RAW_IDENTIFIERS}

    def is_kdm1a(value: str) -> bool:
        return normalize_identifier(value) in kdm1a_identifiers_normalized

    df = load_opencell_table(Path(args.input), args.sheet, logger)
    col_map = detect_columns(list(df.columns), logger)

    def g(row_dict: dict, field: str) -> str:
        col = col_map.get(field)
        return row_dict.get(col, "") if col else ""

    accepted_rows: List[dict] = []
    kdm1a_return_rows: List[dict] = []
    seen_dedup_keys = set()
    counts = {"total_rows": len(df), "matched_primary_edges": 0, "kdm1a_return_edges": 0,
              "already_in_primary_sphere": 0, "skipped_duplicate": 0, "skipped_no_match": 0}

    for _, row in df.iterrows():
        row_dict = row.to_dict()
        bait_gene = g(row_dict, "bait_gene")
        prey_gene = g(row_dict, "prey_gene")
        bait_upper, prey_upper = bait_gene.upper().strip(), prey_gene.upper().strip()

        bait_is_kdm1a, prey_is_kdm1a = is_kdm1a(bait_gene), is_kdm1a(prey_gene)
        bait_is_primary = bait_upper in primary_gene_set
        prey_is_primary = prey_upper in primary_gene_set

        # KDM1A-involving rows: already covered by 03_opencell_extract.py's primary
        # extraction. Not re-added as a secondary candidate -- routed to the return-edge
        # audit file instead of silently dropped.
        if bait_is_kdm1a or prey_is_kdm1a:
            other_gene = prey_gene if bait_is_kdm1a else bait_gene
            if other_gene.upper().strip() in primary_gene_set:
                counts["kdm1a_return_edges"] += 1
                kdm1a_return_rows.append({
                    "connected_through_primary_gene": other_gene,
                    "connected_through_primary_uniprot": primary_uniprot_by_gene.get(other_gene.upper(), ""),
                    "notes": "KDM1A-return edge -- this primary protein's OpenCell record points "
                             "back to KDM1A. Already covered by 03_opencell_extract.py; not counted "
                             "as a secondary candidate here.",
                })
            continue

        if not bait_is_primary and not prey_is_primary:
            counts["skipped_no_match"] += 1
            continue

        already_in_primary = bait_is_primary and prey_is_primary
        if already_in_primary:
            genes_sorted = sorted([bait_gene, prey_gene])
            connected_through_gene = genes_sorted[0]
            secondary_gene = genes_sorted[1]
        else:
            connected_through_gene = bait_gene if bait_is_primary else prey_gene
            secondary_gene = prey_gene if bait_is_primary else bait_gene

        dedup_key = tuple(sorted([bait_upper, prey_upper]))
        if dedup_key in seen_dedup_keys:
            counts["skipped_duplicate"] += 1
            continue
        seen_dedup_keys.add(dedup_key)

        secondary_uniprot = g(row_dict, "prey_uniprot") if (bait_is_primary and not already_in_primary) else \
                             (g(row_dict, "bait_uniprot") if (prey_is_primary and not already_in_primary) else "")
        secondary_protein = g(row_dict, "prey_protein") if (bait_is_primary and not already_in_primary) else \
                             (g(row_dict, "bait_protein") if (prey_is_primary and not already_in_primary) else "")
        score_value, score_col = pick_score(row_dict, col_map)

        connected_uniprot = primary_uniprot_by_gene.get(connected_through_gene.upper().strip(), "")

        role_note = ""
        if already_in_primary:
            counts["already_in_primary_sphere"] += 1
            role_note = "Primary-primary edge -- both interactors are accepted primary proteins. "

        accepted_rows.append({
            "connected_through_primary_gene": connected_through_gene,
            "connected_through_primary_uniprot": connected_uniprot,
            "secondary_partner_gene": secondary_gene,
            "secondary_partner_protein": secondary_protein,
            "secondary_partner_uniprot": secondary_uniprot,
            "already_in_primary_sphere": "true" if already_in_primary else "false",
            "database_source": DATABASE_SOURCE,
            "type_of_evidence_experiment": TYPE_OF_EVIDENCE_EXPERIMENT,
            "evidence_category": EVIDENCE_CATEGORY,
            "cell_line": CELL_LINE,
            "endogenous_or_overexpression": ENDOGENOUS_OR_OVEREXPRESSION,
            "interaction_score": score_value,
            "interaction_score_type": score_col,
            "direct_contact_demonstrated": DIRECT_CONTACT_DEMONSTRATED,
            "evidence_explanation": (
                f"{role_note}OpenCell endogenous-locus tagged IP-MS association between "
                f"{connected_through_gene} (accepted primary) and {secondary_gene} in HEK293T "
                f"cells. Supports endogenous cellular association or co-complex membership; "
                f"does not by itself demonstrate direct molecular contact."
            ),
            "notes": "",
        })
        counts["matched_primary_edges"] += 1

    def write_csv(path, rows, columns, delimiter=","):
        with open(path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=columns, delimiter=delimiter, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    accepted_path = PROCESSED_DIR / "opencell_secondary_evidence.csv"
    return_path = PROCESSED_DIR / "opencell_secondary_kdm1a_return_edges.tsv"
    write_csv(accepted_path, accepted_rows, EVIDENCE_COLUMNS)
    write_csv(return_path, kdm1a_return_rows, KDM1A_RETURN_COLUMNS, delimiter="\t")
    logger.info(f"Wrote {len(accepted_rows)} rows to {accepted_path}")
    logger.info(f"Wrote {len(kdm1a_return_rows)} rows to {return_path}")

    unique_secondary = {r["secondary_partner_gene"] for r in accepted_rows if r["secondary_partner_gene"]}
    matched_primaries = {r["connected_through_primary_gene"].upper() for r in accepted_rows}

    summary = {
        "opencell_table_rows_scanned": counts["total_rows"],
        "primary_proteins_queried": len(primaries),
        "primary_proteins_matched_in_opencell": len(matched_primaries),
        "primary_proteins_no_opencell_records": len(primaries) - len(matched_primaries),
        "matched_primary_edges": counts["matched_primary_edges"],
        "already_in_primary_sphere_edges": counts["already_in_primary_sphere"],
        "kdm1a_return_edges": counts["kdm1a_return_edges"],
        "duplicate_edges_skipped": counts["skipped_duplicate"],
        "rows_with_no_primary_match": counts["skipped_no_match"],
        "unique_secondary_proteins": len(unique_secondary),
        "all_direct_contact_demonstrated_false": all(
            r["direct_contact_demonstrated"] == "false" for r in accepted_rows
        ),
        "note": (
            "All rows use the SAME OpenCell evidence type (endogenous-locus CRISPR-tagged "
            "IP-MS in HEK293T, human) -- no expression-status classification needed, unlike "
            "BioGRID/IntAct secondary extraction. direct_contact_demonstrated is false by rule: "
            "co-IP/AP-MS-type evidence supports co-complex association, not demonstrated direct "
            "physical contact."
        ),
        "run_timestamp": datetime.now().isoformat(),
    }
    summary_path = PROCESSED_DIR / "opencell_secondary_summary.json"
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    logger.info("=" * 60)
    for k, v in summary.items():
        logger.info(f"{k}: {v}")
    logger.info("=" * 60)
    logger.info("Done.")


if __name__ == "__main__":
    main()

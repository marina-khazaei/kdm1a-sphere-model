#!/usr/bin/env python3
"""
01_biogrid_extract.py

PURPOSE
    Query the BioGRID REST API for KDM1A (human) physical interactions,
    restricted to a specific set of Experimental System types representing
    "in vitro / purified" evidence and "candidate direct binary" evidence.
    This is evidence DISCOVERY, not classification. Every row is written
    with Direct_interactor_with_KDM1A = "unresolved" regardless of which
    BioGRID system matched -- BioGRID's own documentation explicitly states
    its interactions should not be assumed to be direct, and per this
    project's rules, no experiment is auto-classified as direct.

    Default evidence filter (edit EVIDENCE_LIST_DEFAULT below, or override
    with --evidence-list, to change what's pulled):

    Tier 1 -- candidate direct, binary, cellular reporter assay
      (commonly overexpressed fusion constructs -- confirm expression
      level and check for indirect bridging protein before accepting):
        Two-hybrid, PCA, FRET

    Tier 1b -- conditional; BioGRID's own definition states this method
      can be done in vivo/near-endogenous OR with purified recombinant
      protein -- the specific PMID must be checked to know which:
        Cross-Linking-MS (XL-MS)

    Tier 2 -- in vivo co-complex / pulldown; explicitly requested for
      this pull, but per this project's direct-contact rule this is NOT
      binary direct evidence on its own (bridging proteins possible):
        Affinity Capture-MS

    Tier 3 -- in vitro / purified protein systems; per this project's
      rule these may be recorded as SUPPORTING evidence only and must
      never by themselves establish cellular direct contact:
        Co-crystal Structure, Reconstituted Complex, Far Western,
        Protein-peptide

DATA SOURCE
    BioGRID REST API (https://webservice.thebiogrid.org/). Requires a
    free access key: register at https://webservice.thebiogrid.org/

USAGE
    python3 01_biogrid_extract.py --access-key YOURKEY
    python3 01_biogrid_extract.py --access-key YOURKEY --evidence-list "Two-hybrid|PCA|FRET"
    (or set the access key once via: export BIOGRID_ACCESS_KEY=YOURKEY)

INPUTS
    None on disk. Live query against the BioGRID REST API.
    NOTE: run this script from inside the KDM1A_compartment project root
    (i.e. `cd KDM1A_compartment` first) -- it writes raw_data/,
    processed_data/, and logs/ relative to the current working directory.

OUTPUTS
    raw_data/biogrid/biogrid_raw_response.json
        The complete, untouched JSON response from BioGRID for this query.

    raw_data/biogrid/biogrid_evidence_codes_available.json
        The full list of Experimental System names BioGRID currently
        supports, fetched live from /evidence/ -- used to validate your
        requested evidence list and warn you if a name doesn't match.

    processed_data/biogrid_invitro_direct_candidates.csv
        One row per BioGRID interaction record. Columns:
        BioGRID_Interaction_ID, KDM1A_gene_symbol, Interactor_gene_symbol,
        Interactor_Entrez_ID, Experimental_System, Experimental_System_Type,
        Evidence_tier_hint, Throughput, PMID, Score,
        Bait_protein, Connected_through_protein, Cell_type,
        Expression_system, Endogenous_or_overexpression,
        Direct_co_complex_proximity_or_functional, Evidence_explanation,
        Source_specific_score_or_statistic, Direct_interactor_with_KDM1A,
        Notes_and_limitations

        Fields BioGRID does not provide (DOI, cell type, expression
        system, endogenous vs. overexpression) are written as "unresolved"
        -- never guessed.

    logs/01_biogrid_extract_<timestamp>.log

DEPENDENCIES
    pip3 install requests

-----------------------------------------------------------------------
KNOWN ISSUE (documented 2026-11, not yet fixed -- see
docs/01-biogrid-extraction.md)

validate_evidence_list() compares the requested terms against BioGRID's
vocabulary with a case-sensitive `in` test. BioGRID's vocabulary is
entirely lowercase ("affinity capture-ms", "fret", ...), so any correctly
spelled term typed in Title Case triggers the "NOT found ... will return
zero matches" warning even when it is valid.

The 22 July 2026 run logged that warning for all four requested terms and
still returned 260 records, which leaves two possibilities: the API is
case-insensitive and the filter worked (warning spurious), or the filter
was ignored and the 260 records are unfiltered.

To settle it, count the distinct Experimental_System values in the output
CSV. If only the requested systems appear, the filter worked.

The fix is to casefold both sides of the comparison, and to send lowercase
terms to the API. It has deliberately NOT been applied here so that this
file matches what was actually run.
-----------------------------------------------------------------------
"""

import argparse
import csv
import json
import logging
import os
import sys
import time
from datetime import datetime
from pathlib import Path

try:
    import requests
except ImportError:
    sys.exit(
        "Missing dependency 'requests'. Install it first with:\n"
        "    python3 -m pip install requests"
    )

# ----------------------------------------------------------------------
# Config
# ----------------------------------------------------------------------

BIOGRID_BASE = "https://webservice.thebiogrid.org"
INTERACTIONS_URL = f"{BIOGRID_BASE}/interactions/"
EVIDENCE_URL = f"{BIOGRID_BASE}/evidence/"

BASE_DIR = Path(".")  # run this script from inside KDM1A_compartment/
RAW_DIR = BASE_DIR / "raw_data" / "biogrid"
PROCESSED_DIR = BASE_DIR / "processed_data"
LOG_DIR = BASE_DIR / "logs"

GENE_SYMBOL = "KDM1A"
TAX_ID = "9606"  # Homo sapiens

EVIDENCE_LIST_DEFAULT = [
    "Two-hybrid",
    "PCA",
    "FRET",
    "Cross-Linking-MS (XL-MS)",
    "Affinity Capture-MS",
    "Co-crystal Structure",
    "Reconstituted Complex",
    "Far Western",
    "Protein-peptide",
]

TIER_HINTS = {
    "Two-hybrid": "Tier1_candidate_direct_cellular_binary_reporter",
    "PCA": "Tier1_candidate_direct_cellular_binary_reporter",
    "FRET": "Tier1_candidate_direct_cellular_proximity",
    "Cross-Linking-MS (XL-MS)": "Tier1b_conditional_check_PMID_for_in_vivo_vs_in_vitro",
    "Affinity Capture-MS": "Tier2_in_vivo_co_complex_not_binary_direct",
    "Co-crystal Structure": "Tier3_in_vitro_purified_supporting_only",
    "Reconstituted Complex": "Tier3_in_vitro_purified_supporting_only",
    "Far Western": "Tier3_in_vitro_purified_supporting_only",
    "Protein-peptide": "Tier3_in_vitro_purified_supporting_only",
}

NOTES_BY_TIER = {
    "Tier1_candidate_direct_cellular_binary_reporter": (
        "Cellular binary reporter assay. Commonly uses overexpressed fusion "
        "constructs. Confirm expression level (endogenous-matched vs. "
        "overexpression) and rule out an indirect bridging protein in the "
        "original paper before accepting as direct contact."
    ),
    "Tier1_candidate_direct_cellular_proximity": (
        "Proximity-based assay (FRET). Confirm cellular context and "
        "expression level in the original paper; close proximity is not "
        "definitive proof of direct binding."
    ),
    "Tier1b_conditional_check_PMID_for_in_vivo_vs_in_vitro": (
        "BioGRID's XL-MS system type covers both live-cell/near-endogenous "
        "crosslinking and in vitro recombinant crosslinking. The specific "
        "publication must be checked to determine which applies before any "
        "direct-contact determination."
    ),
    "Tier2_in_vivo_co_complex_not_binary_direct": (
        "In vivo pulldown / co-complex evidence. Per this project's rule, "
        "this does NOT by itself establish direct binary contact -- an "
        "indirect bridging protein cannot be ruled out from this evidence "
        "alone."
    ),
    "Tier3_in_vitro_purified_supporting_only": (
        "In vitro / purified-protein evidence. Per this project's rule, "
        "this may be recorded as supporting evidence only and must not by "
        "itself establish cellular direct contact."
    ),
}

REQUEST_TIMEOUT = 30
MAX_RETRIES = 3
PAGE_SIZE = 10000  # BioGRID's max per request


# ----------------------------------------------------------------------
# Logging
# ----------------------------------------------------------------------

def setup_logging():
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_path = LOG_DIR / f"01_biogrid_extract_{timestamp}.log"

    logger = logging.getLogger("biogrid_extract")
    logger.setLevel(logging.DEBUG)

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


# ----------------------------------------------------------------------
# BioGRID API helpers
# ----------------------------------------------------------------------

def request_with_retries(logger, url, params, max_retries=MAX_RETRIES):
    for attempt in range(1, max_retries + 1):
        try:
            resp = requests.get(url, params=params, timeout=REQUEST_TIMEOUT)
            resp.raise_for_status()
            return resp
        except requests.exceptions.RequestException as exc:
            logger.warning(f"Request attempt {attempt}/{max_retries} failed: {exc}")
            if attempt == max_retries:
                logger.error(f"Giving up on request to {url}")
                return None
            time.sleep(2 * attempt)
    return None


def fetch_available_evidence_codes(logger, access_key):
    params = {"accesskey": access_key, "format": "json"}
    resp = request_with_retries(logger, EVIDENCE_URL, params)
    if resp is None:
        logger.warning("Could not fetch evidence code list from BioGRID; skipping validation.")
        return None
    try:
        codes = resp.json()
        RAW_DIR.mkdir(parents=True, exist_ok=True)
        (RAW_DIR / "biogrid_evidence_codes_available.json").write_text(
            json.dumps(codes, indent=2)
        )
        return set(codes) if isinstance(codes, list) else set(codes.keys())
    except (ValueError, AttributeError) as exc:
        logger.warning(f"Could not parse evidence code list: {exc}")
        return None


def validate_evidence_list(logger, requested, available):
    if available is None:
        return
    missing = [term for term in requested if term not in available]
    if missing:
        logger.warning(
            f"The following requested evidence terms were NOT found in "
            f"BioGRID's current evidence vocabulary and will return zero "
            f"matches: {missing}. Check exact spelling/casing against "
            f"raw_data/biogrid/biogrid_evidence_codes_available.json"
        )
    else:
        logger.info("All requested evidence terms validated against BioGRID's current vocabulary.")


def fetch_interactions(logger, access_key, evidence_list):
    all_records = {}
    start = 0

    while True:
        params = {
            "accesskey": access_key,
            "format": "json",
            "searchNames": "true",
            "geneList": GENE_SYMBOL,
            "taxId": TAX_ID,
            "includeInteractors": "true",
            "includeInteractorInteractions": "false",
            "interSpeciesExcluded": "true",
            "selfInteractionsExcluded": "true",
            "evidenceList": "|".join(evidence_list),
            "includeEvidence": "true",
            "start": start,
            "max": PAGE_SIZE,
        }

        logger.info(f"Fetching interactions, start={start}, evidenceList={evidence_list}")
        resp = request_with_retries(logger, INTERACTIONS_URL, params)
        if resp is None:
            logger.error("Failed to fetch interactions from BioGRID.")
            break

        try:
            page = resp.json()
        except ValueError as exc:
            logger.error(f"Could not parse BioGRID response as JSON: {exc}")
            logger.error(f"Raw response text (truncated): {resp.text[:500]}")
            break

        if isinstance(page, dict) and page.get("STATUS") == "Error":
            logger.error(f"BioGRID returned an error: {page.get('MESSAGES')}")
            break

        if not page:
            logger.info("No more results returned.")
            break

        all_records.update(page)
        logger.info(f"  Retrieved {len(page)} records this page (running total: {len(all_records)})")

        if len(page) < PAGE_SIZE:
            break
        start += PAGE_SIZE
        time.sleep(0.5)

    return all_records


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Filter BioGRID for KDM1A in vitro / purified and candidate-direct evidence."
    )
    parser.add_argument(
        "--access-key",
        default=os.environ.get("BIOGRID_ACCESS_KEY"),
        help="BioGRID REST access key. Get one free at https://webservice.thebiogrid.org/. "
             "Can also be set via the BIOGRID_ACCESS_KEY environment variable.",
    )
    parser.add_argument(
        "--evidence-list",
        default=None,
        help="Pipe-separated override of the default evidence/system list, "
             'e.g. "Two-hybrid|PCA|FRET". If omitted, uses the built-in default.',
    )
    args = parser.parse_args()

    if not args.access_key:
        sys.exit(
            "No BioGRID access key provided. Get a free key at "
            "https://webservice.thebiogrid.org/ and pass it with --access-key, "
            "or run: export BIOGRID_ACCESS_KEY=yourkey"
        )

    logger = setup_logging()
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    evidence_list = (
        args.evidence_list.split("|") if args.evidence_list else EVIDENCE_LIST_DEFAULT
    )
    logger.info(f"Evidence filter in use: {evidence_list}")

    available_codes = fetch_available_evidence_codes(logger, args.access_key)
    validate_evidence_list(logger, evidence_list, available_codes)

    records = fetch_interactions(logger, args.access_key, evidence_list)
    logger.info(f"Total records retrieved: {len(records)}")

    raw_path = RAW_DIR / "biogrid_raw_response.json"
    raw_path.write_text(json.dumps(records, indent=2))
    logger.info(f"Wrote raw response to {raw_path}")

    if not records:
        logger.warning("No records to write to CSV. Exiting.")
        return

    csv_path = PROCESSED_DIR / "biogrid_invitro_direct_candidates.csv"
    fieldnames = [
        "BioGRID_Interaction_ID", "KDM1A_gene_symbol", "Interactor_gene_symbol",
        "Interactor_Entrez_ID", "Experimental_System", "Experimental_System_Type",
        "Evidence_tier_hint", "Throughput", "PMID", "Score",
        "Bait_protein", "Connected_through_protein", "Cell_type",
        "Expression_system", "Endogenous_or_overexpression",
        "Direct_co_complex_proximity_or_functional", "Evidence_explanation",
        "Source_specific_score_or_statistic", "Direct_interactor_with_KDM1A",
        "Notes_and_limitations",
    ]

    rows_written = 0
    with open(csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()

        for interaction_id, rec in records.items():
            symbol_a = rec.get("OFFICIAL_SYMBOL_A", "")
            symbol_b = rec.get("OFFICIAL_SYMBOL_B", "")

            if symbol_a.upper() == GENE_SYMBOL:
                kdm1a_symbol, interactor_symbol = symbol_a, symbol_b
                interactor_entrez = rec.get("ENTREZ_GENE_B", "unresolved")
            elif symbol_b.upper() == GENE_SYMBOL:
                kdm1a_symbol, interactor_symbol = symbol_b, symbol_a
                interactor_entrez = rec.get("ENTREZ_GENE_A", "unresolved")
            else:
                kdm1a_symbol = "unresolved_check_manually"
                interactor_symbol = f"{symbol_a}/{symbol_b}"
                interactor_entrez = "unresolved"

            system = rec.get("EXPERIMENTAL_SYSTEM", "unresolved")
            tier_hint = TIER_HINTS.get(system, "unresolved_tier_not_in_lookup")
            notes = NOTES_BY_TIER.get(
                tier_hint,
                "System not in this script's tier lookup -- classify manually before use.",
            )

            writer.writerow({
                "BioGRID_Interaction_ID": interaction_id,
                "KDM1A_gene_symbol": kdm1a_symbol,
                "Interactor_gene_symbol": interactor_symbol,
                "Interactor_Entrez_ID": interactor_entrez,
                "Experimental_System": system,
                "Experimental_System_Type": rec.get("EXPERIMENTAL_SYSTEM_TYPE", "unresolved"),
                "Evidence_tier_hint": tier_hint,
                "Throughput": rec.get("THROUGHPUT", "unresolved"),
                "PMID": rec.get("PUBMED_ID", "unresolved"),
                "Score": rec.get("SCORE", ""),
                "Bait_protein": "unresolved (see Notes -- BioGRID A/B convention is not guaranteed bait/prey)",
                "Connected_through_protein": "KDM1A",
                "Cell_type": "unresolved",
                "Expression_system": "unresolved",
                "Endogenous_or_overexpression": "unresolved",
                "Direct_co_complex_proximity_or_functional": tier_hint,
                "Evidence_explanation": f"BioGRID Experimental System: {system}",
                "Source_specific_score_or_statistic": rec.get("SCORE", ""),
                "Direct_interactor_with_KDM1A": "unresolved",
                "Notes_and_limitations": notes,
            })
            rows_written += 1

    logger.info(f"Wrote {rows_written} rows to {csv_path}")
    logger.info(
        "Done. All Direct_interactor_with_KDM1A values are 'unresolved' by design -- "
        "manual PMID review required via 06_direct_contact_review_template.py "
        "before any true/false classification is made."
    )


if __name__ == "__main__":
    main()

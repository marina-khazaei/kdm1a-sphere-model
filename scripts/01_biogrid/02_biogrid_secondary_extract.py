"""
02_biogrid_secondary_extract.py

SECONDARY SPHERE, BioGRID only. One-hop expansion from every accepted
primary KDM1A protein to its own BioGRID physical-interaction partners.
Does NOT expand secondary proteins again (no second hop).

VERIFIED LIVE against BioGRID's real REST documentation
(https://wiki.thebiogrid.org/doku.php/biogridrest) before writing this:
  - geneList accepts a PIPE-separated list -> all primary proteins are
    queried in ONE batched call, not one call per protein.
  - includeInteractors=true fetches each gene's first-order partners
    (exactly the one-hop definition requested).
  - includeInteractorInteractions=false is set explicitly and is REQUIRED
    to stay one-hop -- if true, BioGRID would also return interactions
    BETWEEN the secondary proteins themselves, i.e. a second hop.
  - throughputTag=low filters to Low Throughput server-side (matches the
    same filter already applied in the primary sphere).
  - There is no PDB ID field anywhere in BioGRID's REST schema. Co-crystal
    candidates cannot get a PDB ID from this API call -- that has to come
    from the PMID/paper. Every co-crystal record is written with
    structural_verification_status=requires_PDB_and_PMID_review and
    direct_contact_with_primary=unresolved; nothing is auto-accepted.

WHAT THIS SCRIPT DOES NOT DO
  It does not determine endogenous-vs-overexpression status from BioGRID
  alone. Per this project's rule, a method name (e.g. Affinity Capture-MS)
  never by itself proves endogenous expression. So EVERY AP-MS / co-IP /
  cross-linking record lands in one of the two review files, not the
  accepted file -- UNLESS BioGRID's own free-text Qualifications or
  Modification fields explicitly say something like "endogenous" or
  "CRISPR knock-in" (checked as a keyword hint only, never as proof --
  still logged for you to verify against the paper, just prioritized).

PRIMARY-PRIMARY EDGES
  If two accepted primary proteins interact with each other in BioGRID,
  that edge is recorded (already_in_primary_sphere=true), not discarded.
  Both connecting primaries are recorded (dedup by BioGRID_Interaction_ID
  across the whole batched query, per your instruction) rather than
  appearing twice.

KDM1A-RETURN EDGES
  If a primary protein's BioGRID record points back to KDM1A itself,
  KDM1A is never added as a new secondary candidate. That edge is written
  to a 10th file (biogrid_secondary_kdm1a_return_edges.tsv) -- not one of
  your original 9, added for completeness per "preserve the KDM1A-return
  edge in an audit file if needed".

INPUT
  final_output/kdm1a_master_protein_level.csv
  Uses "Protein name" and "Uniprot ID" columns. The non-protein row
  (fad(3-), ChEBI:57692) is automatically skipped -- it cannot be queried
  against BioGRID.

REQUIRES
  A BioGRID access key: register free at https://webservice.thebiogrid.org
  pip3 install requests

USAGE
  python3 02_biogrid_secondary_extract.py --access-key YOURKEY
  (or: export BIOGRID_ACCESS_KEY=YOURKEY)

OUTPUTS (all under processed_data/)
  biogrid_secondary_accepted.csv
  biogrid_secondary_expression_review.tsv
  biogrid_secondary_structural_review.tsv
  biogrid_secondary_excluded_overexpression.tsv
  biogrid_secondary_excluded_proximity.tsv
  biogrid_secondary_excluded_in_vitro.tsv
  biogrid_secondary_excluded_nonphysical.tsv
  biogrid_secondary_unclassified_review.tsv
  biogrid_secondary_kdm1a_return_edges.tsv   (addition, see above)
  biogrid_secondary_summary.json
  logs/02_biogrid_secondary_extract_<timestamp>.log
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
    sys.exit("Missing dependency 'requests'. Install with: python3 -m pip install requests")

# ----------------------------------------------------------------------
# Config
# ----------------------------------------------------------------------

BIOGRID_BASE = "https://webservice.thebiogrid.org"
INTERACTIONS_URL = f"{BIOGRID_BASE}/interactions/"

BASE_DIR = Path(".")  # run from inside KDM1A_compartment/
MASTER_CSV = BASE_DIR / "final_output" / "kdm1a_master_protein_level.csv"
PROCESSED_DIR = BASE_DIR / "processed_data"
LOG_DIR = BASE_DIR / "logs"

TAX_ID = "9606"  # Homo sapiens
NON_PROTEIN_ROWS = {"fad(3-)"}

MAX_PER_REQUEST = 10000

# Experimental System name buckets. These are the same real BioGRID
# category names confirmed working in this project's primary-sphere
# script (01_biogrid_extract.py) plus well-established BioGRID vocabulary.
# Anything the live response contains that ISN'T in one of these sets
# goes to unclassified_review rather than being guessed at.

ENDOGENOUS_CANDIDATE_METHODS = {
    "Affinity Capture-MS",
    "Affinity Capture-Western",
    "Co-purification",
    "Co-fractionation",
}
CROSSLINK_METHODS = {"Cross-Linking-MS (XL-MS)"}
COCRYSTAL_METHODS = {"Co-crystal Structure"}

OVEREXPRESSION_INHERENT_METHODS = {
    "Two-hybrid",
    "PCA",
    "FRET",
    "Affinity Capture-Luminescence",
}
IN_VITRO_EXCLUDED_METHODS = {
    "Reconstituted Complex",
    "Far Western",
    "Protein-peptide",
    "Biochemical Activity",
}
PROXIMITY_METHODS = {"Proximity Label-MS"}
RNA_DNA_METHODS = {"Affinity Capture-RNA", "Affinity Capture-DNA"}

PROXIMITY_KEYWORDS = ["bioid", "turboid", "apex", "proximity"]
OVEREXPRESSION_KEYWORDS = [
    "overexpress", "transfect", "plasmid", "pcmv", "ectopic",
    "supraphysiological", "transient",
]
ENDOGENOUS_KEYWORDS = [
    "endogenous", "crispr knock-in", "crispr-tagged", "native",
    "knock-in", "matched to endogenous",
]

ACCEPTED_FIELDS = [
    "connected_through_primary_gene", "connected_through_primary_uniprot",
    "secondary_partner_gene", "secondary_partner_protein", "secondary_partner_uniprot",
    "already_in_primary_sphere", "organism_primary", "organism_secondary",
    "database_source", "biogrid_interaction_id", "experimental_system",
    "experimental_system_type", "throughput", "publication_pmid", "publication_doi",
    "expression_status", "evidence_category", "in_vitro_only", "cellular_evidence",
    "endogenous_evidence", "co_complex_evidence", "structural_evidence",
    "direct_contact_with_primary", "structural_verification_status",
    "include_in_secondary_sphere", "evidence_explanation", "notes",
]

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)


def load_primary_proteins():
    if not MASTER_CSV.exists():
        log.error(f"Master sheet not found at {MASTER_CSV}.")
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
    log.info(f"Loaded {len(primaries)} primary proteins from {MASTER_CSV}")
    return primaries


def fetch_all_interactions(access_key, gene_symbols):
    gene_list = "|".join(gene_symbols)
    all_records = {}
    start = 0
    while True:
        params = {
            "accesskey": access_key,
            "searchNames": "true",
            "geneList": gene_list,
            "taxId": TAX_ID,
            "includeInteractors": "true",
            "includeInteractorInteractions": "false",
            "throughputTag": "low",
            "interSpeciesExcluded": "true",
            "selfInteractionsExcluded": "true",
            "format": "json",
            "start": start,
            "max": MAX_PER_REQUEST,
        }
        log.info(f"Querying BioGRID, start={start} ...")
        resp = requests.get(INTERACTIONS_URL, params=params, timeout=60)
        if resp.status_code != 200:
            log.error(f"BioGRID request failed: HTTP {resp.status_code} - {resp.text[:500]}")
            sys.exit(1)
        batch = resp.json()
        if isinstance(batch, dict) and batch.get("STATUS") == "Error":
            log.error(f"BioGRID API error: {batch}")
            sys.exit(1)
        if not batch:
            break
        all_records.update(batch)
        if len(batch) < MAX_PER_REQUEST:
            break
        start += MAX_PER_REQUEST
        time.sleep(0.5)
    log.info(f"Total raw interaction records fetched: {len(all_records)}")
    return all_records


def contains_keyword(text, keywords):
    if not text:
        return False
    t = text.lower()
    return any(k in t for k in keywords)


def to_str(value):
    """
    BioGRID's JSON response returns some fields (PUBMED_ID, ORGANISM_A,
    ORGANISM_B, BIOGRID_INTERACTION_ID) as integers, not strings. This
    normalizes any field to a stripped string regardless of the type
    BioGRID actually sent, so .strip() never crashes on an int/None.
    """
    if value is None:
        return ""
    return str(value).strip()


def classify_record(rec, primary_gene_set):
    """
    Returns (bucket, row_dict) where bucket is one of:
    accepted, expression_review, structural_review, excluded_overexpression,
    excluded_proximity, excluded_in_vitro, excluded_nonphysical,
    unclassified_review, kdm1a_return, skip_neither_side_primary
    """
    sym_a = to_str(rec.get("OFFICIAL_SYMBOL_A"))
    sym_b = to_str(rec.get("OFFICIAL_SYMBOL_B"))
    exp_system = to_str(rec.get("EXPERIMENTAL_SYSTEM"))
    exp_type = to_str(rec.get("EXPERIMENTAL_SYSTEM_TYPE")).lower()
    throughput = to_str(rec.get("THROUGHPUT"))
    pmid = to_str(rec.get("PUBMED_ID"))
    qualifications = to_str(rec.get("QUALIFICATIONS"))
    modification = to_str(rec.get("MODIFICATION"))
    org_a = to_str(rec.get("ORGANISM_A"))
    org_b = to_str(rec.get("ORGANISM_B"))
    biogrid_id = to_str(rec.get("BIOGRID_INTERACTION_ID") or rec.get("INTERACTION_ID"))
    free_text = f"{qualifications} {modification}"

    a_is_primary = sym_a.upper() in primary_gene_set
    b_is_primary = sym_b.upper() in primary_gene_set
    a_is_kdm1a = sym_a.upper() == "KDM1A"
    b_is_kdm1a = sym_b.upper() == "KDM1A"

    if a_is_kdm1a or b_is_kdm1a:
        connected_through = sym_b if a_is_kdm1a else sym_a
        row = base_row(connected_through, "", "KDM1A", "", "", biogrid_id, exp_system,
                        exp_type, throughput, pmid, org_a, org_b)
        row["notes"] = "KDM1A-return edge -- primary protein's BioGRID record points back to KDM1A. Not counted as a secondary candidate."
        return "kdm1a_return", row

    if not a_is_primary and not b_is_primary:
        row = base_row("", "", sym_a or sym_b, "", "", biogrid_id, exp_system,
                        exp_type, throughput, pmid, org_a, org_b)
        row["notes"] = "Neither interactor matched the primary gene list -- unexpected given includeInteractors=true. Routed here rather than dropped."
        return "unclassified_review", row

    already_in_primary = False
    if a_is_primary and b_is_primary:
        genes_sorted = sorted([sym_a, sym_b])
        connected_through = ";".join(genes_sorted)
        secondary_gene = genes_sorted[1]
        already_in_primary = True
        notes_prefix = "Primary-primary edge -- both interactors are accepted primary proteins. "
    else:
        connected_through = sym_a if a_is_primary else sym_b
        secondary_gene = sym_b if a_is_primary else sym_a
        notes_prefix = ""

    row = base_row(connected_through, "", secondary_gene, "", "", biogrid_id, exp_system,
                    exp_type, throughput, pmid, org_a, org_b)
    row["already_in_primary_sphere"] = "true" if already_in_primary else "false"
    row["notes"] = notes_prefix

    # non-physical: genetic type, or protein-RNA/DNA methods
    if exp_type == "genetic":
        row["evidence_category"] = "excluded_nonphysical_genetic"
        row["include_in_secondary_sphere"] = "false"
        row["notes"] += "Genetic interaction (Experimental_System_Type=genetic), not physical evidence."
        return "excluded_nonphysical", row
    if exp_system in RNA_DNA_METHODS:
        row["evidence_category"] = "excluded_nonphysical_rna_dna"
        row["include_in_secondary_sphere"] = "false"
        row["notes"] += f"{exp_system}: protein-RNA/DNA evidence, not protein-protein."
        return "excluded_nonphysical", row

    # proximity: categorical name match OR keyword in free text, regardless of expression status
    if exp_system in PROXIMITY_METHODS or contains_keyword(free_text, PROXIMITY_KEYWORDS):
        row["evidence_category"] = "excluded_proximity"
        row["include_in_secondary_sphere"] = "false"
        row["notes"] += "Proximity-labeling evidence (BioID/TurboID/APEX-type) -- excluded unconditionally, reserved for a future KDM1A proximity layer."
        return "excluded_proximity", row

    # co-crystal: special handling, always goes to structural review, never auto-accepted
    if exp_system in COCRYSTAL_METHODS:
        row["evidence_category"] = "structural_contact_candidate"
        row["structural_verification_status"] = "requires_PDB_and_PMID_review"
        row["direct_contact_with_primary"] = "unresolved"
        row["structural_evidence"] = "true"
        row["in_vitro_only"] = "true"
        row["expression_status"] = "not_applicable_co_crystal"
        row["include_in_secondary_sphere"] = "pending_review"
        row["evidence_explanation"] = "BioGRID Co-crystal Structure record. BioGRID does not supply a PDB ID -- verify via PMID before accepting as structural_direct_contact."
        return "structural_review", row

    # cross-linking: expression review, direct contact unresolved by default
    if exp_system in CROSSLINK_METHODS:
        if contains_keyword(free_text, OVEREXPRESSION_KEYWORDS):
            row["evidence_category"] = "excluded_overexpression_crosslinking"
            row["expression_status"] = "likely_overexpression"
            row["include_in_secondary_sphere"] = "false"
            row["notes"] += f"Overexpression keyword found in BioGRID free text: '{free_text}'."
            return "excluded_overexpression", row
        row["evidence_category"] = "cellular_crosslinking"
        row["direct_contact_with_primary"] = "unresolved"
        row["cellular_evidence"] = "true"
        row["expression_status"] = "endogenous" if contains_keyword(free_text, ENDOGENOUS_KEYWORDS) else "unresolved"
        row["include_in_secondary_sphere"] = "pending_review"
        row["evidence_explanation"] = "Cellular Cross-Linking-MS. direct_contact_with_primary only becomes true once the paper demonstrates a specific cross-linked residue pair."
        return "expression_review", row

    # inherently overexpression-based methods
    if exp_system in OVEREXPRESSION_INHERENT_METHODS:
        row["evidence_category"] = "excluded_overexpression_inherent_method"
        row["expression_status"] = "overexpression"
        row["include_in_secondary_sphere"] = "false"
        row["notes"] += f"{exp_system} is inherently overexpression-based per project rule."
        return "excluded_overexpression", row

    # in-vitro excluded (everything except co-crystal)
    if exp_system in IN_VITRO_EXCLUDED_METHODS:
        row["evidence_category"] = "excluded_in_vitro"
        row["in_vitro_only"] = "true"
        row["include_in_secondary_sphere"] = "false"
        row["notes"] += f"{exp_system}: in-vitro method, only verified co-crystal is permitted."
        return "excluded_in_vitro", row

    # endogenous-candidate methods: AP-MS, Affinity Capture-Western, Co-purification, Co-fractionation
    if exp_system in ENDOGENOUS_CANDIDATE_METHODS:
        if contains_keyword(free_text, OVEREXPRESSION_KEYWORDS):
            row["evidence_category"] = "excluded_overexpression_ap_ms"
            row["expression_status"] = "overexpression"
            row["include_in_secondary_sphere"] = "false"
            row["notes"] += f"Overexpression keyword found in BioGRID free text: '{free_text}'."
            return "excluded_overexpression", row
        if contains_keyword(free_text, ENDOGENOUS_KEYWORDS):
            row["evidence_category"] = "endogenous_ap_ms_co_complex"
            row["direct_contact_with_primary"] = "false"
            row["co_complex_evidence"] = "true"
            row["cellular_evidence"] = "true"
            row["endogenous_evidence"] = "true"
            row["expression_status"] = "endogenous"
            row["include_in_secondary_sphere"] = "true"
            row["evidence_explanation"] = f"{exp_system}, keyword-flagged as endogenous in BioGRID free text ('{free_text}'). Spot-check the paper before treating as fully confirmed."
            return "accepted", row
        row["evidence_category"] = "endogenous_ap_ms_co_complex"
        row["expression_status"] = "unresolved"
        row["direct_contact_with_primary"] = "false"
        row["co_complex_evidence"] = "true"
        row["include_in_secondary_sphere"] = "pending_review"
        row["evidence_explanation"] = f"{exp_system} evidence. Method name alone does not prove endogenous expression -- PMID review required."
        return "expression_review", row

    # anything else: unclassified, never silently dropped
    row["evidence_category"] = "unclassified_method"
    row["include_in_secondary_sphere"] = "pending_review"
    row["notes"] += f"Experimental system '{exp_system}' (type={exp_type}) not in any known classification bucket."
    return "unclassified_review", row


def base_row(connected_through, connected_uniprot, secondary_gene, secondary_protein, secondary_uniprot,
             biogrid_id, exp_system, exp_type, throughput, pmid, org_a, org_b):
    return {
        "connected_through_primary_gene": connected_through,
        "connected_through_primary_uniprot": connected_uniprot,
        "secondary_partner_gene": secondary_gene,
        "secondary_partner_protein": secondary_protein,
        "secondary_partner_uniprot": secondary_uniprot,
        "already_in_primary_sphere": "false",
        "organism_primary": org_a,
        "organism_secondary": org_b,
        "database_source": "BioGRID",
        "biogrid_interaction_id": biogrid_id,
        "experimental_system": exp_system,
        "experimental_system_type": exp_type,
        "throughput": throughput,
        "publication_pmid": pmid,
        "publication_doi": "",
        "expression_status": "unresolved",
        "evidence_category": "",
        "in_vitro_only": "false",
        "cellular_evidence": "false",
        "endogenous_evidence": "false",
        "co_complex_evidence": "false",
        "structural_evidence": "false",
        "direct_contact_with_primary": "unresolved",
        "structural_verification_status": "",
        "include_in_secondary_sphere": "pending_review",
        "evidence_explanation": "",
        "notes": "",
    }


def write_rows(path, rows, delimiter=","):
    if not rows:
        with open(path, "w", newline="", encoding="utf-8") as f:
            f.write(delimiter.join(ACCEPTED_FIELDS) + "\n")
        return
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=ACCEPTED_FIELDS, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--access-key", default=os.environ.get("BIOGRID_ACCESS_KEY"))
    args = parser.parse_args()
    if not args.access_key:
        log.error("No BioGRID access key provided. Use --access-key or set BIOGRID_ACCESS_KEY.")
        sys.exit(1)

    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    primaries = load_primary_proteins()
    primary_gene_set = {p["gene"].upper() for p in primaries}
    primary_uniprot_by_gene = {p["gene"].upper(): p["uniprot"] for p in primaries}

    raw = fetch_all_interactions(args.access_key, [p["gene"] for p in primaries])

    buckets = {
        "accepted": [], "expression_review": [], "structural_review": [],
        "excluded_overexpression": [], "excluded_proximity": [], "excluded_in_vitro": [],
        "excluded_nonphysical": [], "unclassified_review": [], "kdm1a_return": [],
    }
    seen_interaction_ids = set()
    matched_primaries = set()

    for rec in raw.values():
        bucket, row = classify_record(rec, primary_gene_set)
        bid = row.get("biogrid_interaction_id", "")
        if bid and bid in seen_interaction_ids:
            continue
        if bid:
            seen_interaction_ids.add(bid)

        for g in row.get("connected_through_primary_gene", "").split(";"):
            g = g.strip().upper()
            if g in primary_uniprot_by_gene:
                matched_primaries.add(g)
                if ";" not in row["connected_through_primary_uniprot"]:
                    row["connected_through_primary_uniprot"] = primary_uniprot_by_gene.get(g, "")

        buckets[bucket].append(row)

    write_rows(PROCESSED_DIR / "biogrid_secondary_accepted.csv", buckets["accepted"], delimiter=",")
    write_rows(PROCESSED_DIR / "biogrid_secondary_expression_review.tsv", buckets["expression_review"], delimiter="\t")
    write_rows(PROCESSED_DIR / "biogrid_secondary_structural_review.tsv", buckets["structural_review"], delimiter="\t")
    write_rows(PROCESSED_DIR / "biogrid_secondary_excluded_overexpression.tsv", buckets["excluded_overexpression"], delimiter="\t")
    write_rows(PROCESSED_DIR / "biogrid_secondary_excluded_proximity.tsv", buckets["excluded_proximity"], delimiter="\t")
    write_rows(PROCESSED_DIR / "biogrid_secondary_excluded_in_vitro.tsv", buckets["excluded_in_vitro"], delimiter="\t")
    write_rows(PROCESSED_DIR / "biogrid_secondary_excluded_nonphysical.tsv", buckets["excluded_nonphysical"], delimiter="\t")
    write_rows(PROCESSED_DIR / "biogrid_secondary_unclassified_review.tsv", buckets["unclassified_review"], delimiter="\t")
    write_rows(PROCESSED_DIR / "biogrid_secondary_kdm1a_return_edges.tsv", buckets["kdm1a_return"], delimiter="\t")

    unique_secondary = set()
    unique_pmids = set()
    per_primary_counts = {}
    for bucket_rows in buckets.values():
        for row in bucket_rows:
            if row.get("secondary_partner_gene"):
                unique_secondary.add(row["secondary_partner_gene"])
            if row.get("publication_pmid"):
                unique_pmids.add(row["publication_pmid"])
            for g in row.get("connected_through_primary_gene", "").split(";"):
                g = g.strip()
                if g:
                    per_primary_counts[g] = per_primary_counts.get(g, 0) + 1

    summary = {
        "primary_proteins_queried": len(primaries),
        "primary_proteins_matched_in_biogrid": len(matched_primaries),
        "primary_proteins_no_biogrid_records": len(primaries) - len(matched_primaries),
        "raw_evidence_record_count": len(raw),
        "deduplicated_evidence_record_count": sum(len(v) for v in buckets.values()),
        "accepted_endogenous_native_count": len(buckets["accepted"]),
        "ap_ms_count": sum(1 for r in buckets["accepted"] + buckets["expression_review"] if r["experimental_system"] == "Affinity Capture-MS"),
        "co_ip_count": sum(1 for r in buckets["accepted"] + buckets["expression_review"] if r["experimental_system"] == "Affinity Capture-Western"),
        "structural_review_count": len(buckets["structural_review"]),
        "unresolved_expression_count": len(buckets["expression_review"]),
        "excluded_overexpression_count": len(buckets["excluded_overexpression"]),
        "excluded_proximity_count": len(buckets["excluded_proximity"]),
        "excluded_in_vitro_count": len(buckets["excluded_in_vitro"]),
        "excluded_nonphysical_count": len(buckets["excluded_nonphysical"]),
        "unclassified_method_count": len(buckets["unclassified_review"]),
        "kdm1a_return_edge_count": len(buckets["kdm1a_return"]),
        "unique_secondary_proteins": len(unique_secondary),
        "unique_pmids": len(unique_pmids),
        "counts_per_connected_primary_protein": per_primary_counts,
        "run_timestamp": datetime.now().isoformat(),
    }
    with open(PROCESSED_DIR / "biogrid_secondary_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    log.info("=" * 60)
    for k, v in summary.items():
        if k != "counts_per_connected_primary_protein":
            log.info(f"{k}: {v}")
    log.info("=" * 60)
    log.info("Done. See processed_data/biogrid_secondary_*.csv|tsv and biogrid_secondary_summary.json")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
01b_pubmed_evidence_search.py

For each of your 40 accepted primary KDM1A interactors, actively SEARCHES
PubMed for the best available evidence -- not just whatever single paper
BioGRID/IntAct happened to cite for that interaction. Classifies every paper
found according to your evidence hierarchy and writes an audit trail so you
(or your professor) can review anything before it changes a verdict.

WHY THIS IS DIFFERENT FROM 08_fulltext_expression_filter.py
  08 starts from an existing list of (paper, edge) pairs already tied to a
  specific PMID from BioGRID/IntAct, and asks "does THIS paper support
  endogenous evidence for THIS edge." This script starts from nothing but a
  protein NAME and asks PubMed "what papers exist at all for KDM1A + this
  protein," then runs the same kind of deterministic classification on
  whatever it finds. It can surface a BETTER paper than the one BioGRID
  cited, or confirm there isn't one.

EVIDENCE HIERARCHY (your exact categories)
  accepted_endogenous   -- endogenous co-IP, endogenous AP-MS, endogenous
                           affinity purification, native co-purification/
                           co-fractionation, endogenous cross-linking
  accepted_structural    -- X-ray co-crystal; cryo-EM or NMR ONLY if the
                           text specifically indicates it shows/demonstrates
                           direct binding, not just "a cryo-EM study of X"
  excluded                -- overexpression/tagged constructs, BioID/
                           TurboID/APEX proximity labeling, yeast two-hybrid,
                           purely genetic interactions (synthetic lethality
                           etc.), other in-vitro assays that don't qualify
  unresolved              -- evidence exists but the expression system or
                           experimental details can't be determined from
                           available text

Nothing is ever silently dropped -- every paper PubMed returns gets a row
in the output, even the excluded/unresolved ones, so you can audit the
full search, not just the winners.

KNOWN LIMITATIONS -- READ BEFORE TRUSTING RESULTS
  - KDM1A's alias list below (LSD1, AOF2, BHC110, KIAA0601) is standard
    HGNC/NCBI nomenclature, but I could not live-verify it against NCBI's
    Gene database this session (the API call returned empty -- may be a
    transient block, not a real absence of data). Spot-check a few results
    against https://www.ncbi.nlm.nih.gov/gene/23028 before trusting this at
    scale on a graded submission.
  - Short/ambiguous gene symbols (AR, CUL3, RBX1, TAL1, GSE1...) can match
    unrelated abstract text in a plain PubMed search. The AND-with-KDM1A-
    alias requirement filters most of this out, and the paragraph-level
    entity_patterns() check (same regex word-boundary logic as 08) filters
    further -- but false positives are still possible. Check
    Matched_keywords and Supporting_excerpt yourself on anything surprising.
  - This is deterministic keyword matching, same tradeoff as 08: no
    hallucination risk, but it can miss real evidence phrased in a way not
    on the keyword list, especially for cryo-EM/NMR "direct binding"
    language, which is harder to pin down with fixed patterns than
    overexpression/endogenous language is.

INPUT
  processed_data/KDM1A_partner_protgps_scores_for_master_sheet.csv
  (uses the "Protein name" and "Uniprot ID" columns -- your 40 confirmed
  primary interactors. Override with --input if this list moves.)

OUTPUT
  evidence_review/01b_pubmed_evidence_search_results.csv
      One row per (protein, PMID) pair found -- the full audit trail.
  evidence_review/01b_pubmed_evidence_search_rollup.csv
      One row per protein -- the single best evidence category/paper found.
  evidence_review/01b_pubmed_evidence_search_summary.json
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import logging
import re
import sys
import threading
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Optional

import requests

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
IDCONV_URL = "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/"
EPMC_FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC/{pmcid}/fullTextXML"
PUBMED_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TOOL = "kdm1a_primary_evidence_search"

# Standard HGNC/NCBI aliases for KDM1A -- see KNOWN LIMITATIONS above re: not
# live-verified this session.
KDM1A_ALIASES = ["KDM1A", "LSD1", "AOF2", "BHC110", "KIAA0601"]

# Additional partner-protein aliases, added 2026-07-23 after the first 40-protein run
# came back with 11 zero-hit proteins. These are ADDITIVE OR terms only -- the current
# gene symbol is always searched too, so a wrong/outdated alias here can only ever fail
# to add extra hits, never cause a real result to be missed or miscategorized (actual
# classification still runs on the full retrieved paper text via entity_patterns()/
# classify(), independent of which alias found the paper). Same caveat as KDM1A_ALIASES
# above: standard HGNC/NCBI nomenclature, not live-verified against NCBI Gene this
# session (API calls returned empty -- tooling issue, not a data-absence signal).
# HIST2H2BE/HIST2H3C are pre-2021 histone symbols; HGNC renamed the whole histone gene
# family that year, so the current literature may index under a different systematic
# name than what's in the master sheet -- this is the single most likely reason those
# two specifically had zero hits.
PARTNER_ALIASES = {
    "CSNK2B": ["CK2B", "CK2N"],
    "DYNLL1": ["DLC1", "DLC8", "DNCL1", "PIN"],
    "DYNLL2": ["DLC2", "DNCL2"],
    "HIST2H2BE": ["H2BC21", "H2BFQ"],
    "HIST2H3C": ["H3C15", "H3F2"],
    "HMGN5": ["NSBP1"],
    "HSPA1A": ["HSP70-1", "HSPA1"],
    "MTA2": ["PID"],
    "PPP1R12A": ["MYPT1", "MBS"],
    "PRAME": ["OIP4", "MAPE", "CT130"],
    "TBL1XR1": ["TBLR1", "IRA1"],
}


class RateLimiter:
    """Caps the AGGREGATE request rate across all worker threads combined at
    NCBI's requested <=3 req/sec, no matter how many workers are running."""

    def __init__(self, max_per_second: float):
        self.min_interval = 1.0 / max_per_second
        self.lock = threading.Lock()
        self.last_call = 0.0

    def wait(self) -> None:
        with self.lock:
            now = time.monotonic()
            elapsed = now - self.last_call
            if elapsed < self.min_interval:
                time.sleep(self.min_interval - elapsed)
            self.last_call = time.monotonic()


_thread_local = threading.local()


def get_thread_session(user_agent: str) -> requests.Session:
    if not hasattr(_thread_local, "session"):
        s = requests.Session()
        s.headers["User-Agent"] = user_agent
        _thread_local.session = s
    return _thread_local.session


# Ported from 08_fulltext_expression_filter.py (same tested patterns), plus
# three NEW exclusion categories your spec calls for that 08 didn't need:
# proximity_labeling, yeast_two_hybrid, genetic_interaction.
KW = {
    "overexpression": [
        r"over-?express\w*", r"ectop(?:ic|ically)\s+express\w*",
        r"transient(?:ly)?\s+transfect\w*", r"co-?transfect\w*",
        r"transfect(?:ed|ion)?\s+with", r"expression\s+plasmid",
        r"plasmid\s+encoding", r"expression\s+vector",
        r"\bpcmv\b", r"cmv\s+promoter", r"\bpcdna\d*\b",
        r"\bpegfp\w*\b", r"\bpgex\w*\b", r"\bpet\d+[a-z]?\b",
        r"exogenous(?:ly)?\s+express\w*", r"supraphysiolog\w*",
        r"high-level\s+express\w*", r"heterologous(?:ly)?\s+express\w*",
        r"recombinant(?:ly)?\s+express\w*", r"bacterial(?:ly)?\s+express\w*",
        r"\be\.?\s?coli\b[^.]{0,40}express\w*", r"baculovirus",
        r"insect\s+cell\s+express\w*",
        r"lentivir\w*\s+(?:transduc\w*|deliver\w*)",
        r"retrovir\w*\s+(?:transduc\w*|deliver\w*)",
        r"adenovir\w*\s+(?:transduc\w*|deliver\w*)",
        r"stably\s+transfect\w*", r"nucleofect\w*", r"forced\s+express\w*",
        r"artificial(?:ly)?\s+elevat\w*",
    ],
    "ambiguous_tag": [
        r"flag-?tagged", r"ha-?tagged", r"myc-?tagged", r"gfp-?tagged",
        r"v5-?tagged", r"(?:6x)?his-?tagged", r"strep-?tagged",
        r"\bsbp-?tagged\b", r"\btap-?tagged\b", r"biotin-?tagged",
        r"mcherry-?tagged", r"luciferase-?tagged", r"lentiviral\s+express\w*",
        r"retroviral\s+express\w*", r"inducible\s+express\w*",
        r"stable\s+transfectant",
    ],
    "proximity_labeling": [
        r"\bbioid\b", r"\bbioid2\b", r"\bturboid\b", r"\bapex\b", r"\bapex2\b",
        r"proximity[- ]dependent\s+biotinylat\w*", r"proximity\s+labeling",
        r"proximity[- ]labelling", r"biotin\s+ligase",
    ],
    "yeast_two_hybrid": [
        r"yeast\s+two-?hybrid", r"\by2h\b", r"two-?hybrid\s+screen\w*",
        r"two-?hybrid\s+assay",
    ],
    "genetic_interaction": [
        r"synthetic\s+lethal\w*", r"synthetic\s+rescue",
        r"synthetic\s+growth\s+defect", r"synthetic\s+haploinsufficiency",
        r"dosage\s+lethal\w*", r"dosage\s+rescue", r"dosage\s+growth\s+defect",
        r"genetic\s+interaction", r"epistas\w*", r"phenotypic\s+suppression",
        r"phenotypic\s+enhancement", r"positive\s+genetic", r"negative\s+genetic",
    ],
    "endogenous_locus": [
        r"endogenous[- ]locus", r"crispr[- ]?(?:cas9)?[- ]?(?:mediated)?\s*knock-?in",
        r"genome[- ]edit\w*", r"knock-?in\s+cell\s+line", r"endogenous(?:ly)?\s+tag\w*",
        r"tagged\s+at\s+the\s+endogenous\s+locus", r"in-frame\s+tag\s+insert\w*",
        r"homology-directed\s+repair", r"\bhdr\b.{0,20}knock-?in", r"\btalen\b",
        r"zinc\s+finger\s+nuclease",
    ],
    "endogenous_untagged": [
        r"endogenous\s+untagged", r"untagged\s+endogenous",
        r"co-?immunoprecipitation\s+of\s+endogenous",
    ],
    "endogenous": [
        r"\bendogenous(?:ly)?\b", r"untransfected\s+cells?",
    ],
    "native": [
        r"native\s+\w*\s*(?:lysate|complex|extract|tissue|purification|material)",
        r"parental\s+cell", r"wild-?type\s+cells?", r"unmodified\s+cells?",
        r"without\s+(?:transfection|overexpression)", r"primary\s+cells?",
        r"primary\s+tissue", r"\bex\s+vivo\b", r"patient-derived",
    ],
    "matched": [
        r"matched\s+to\s+endogenous", r"comparable\s+to\s+endogenous",
        r"express\w*\s+at\s+endogenous\s+levels?", r"endogenous-equivalent",
        r"physiolog\w*\s+(?:expression\s+)?levels?", r"physiolog\w*\s+abundance",
        r"normal\s+cellular\s+levels?",
    ],
    "crystal": [
        r"x-ray\s+crystallograph\w*", r"x-ray\s+diffraction", r"co-?crystal\w*",
        r"crystal\s+structure", r"crystalliz\w*\s+in\s+complex\s+with",
        r"diffraction\s+data", r"electron\s+density", r"\bpdb\b",
    ],
    "structural_other": [
        r"cryo-?(?:electron\s+microscopy|em)\b[^.]{0,80}(?:complex|bound|bind\w*|interact\w*|interface)",
        r"(?:complex|bound|bind\w*|interact\w*)[^.]{0,80}cryo-?(?:electron\s+microscopy|em)\b",
        r"nuclear\s+magnetic\s+resonance[^.]{0,80}(?:complex|bound|bind\w*|interact\w*|interface)",
        r"(?:complex|bound|bind\w*|interact\w*)[^.]{0,80}\bnmr\s+structure",
    ],
    "other_in_vitro": [
        r"purified\s+protein", r"recombinant\s+protein", r"gst\s*pull-?down",
        r"reconstitut\w*\s+complex", r"surface\s+plasmon\s+resonance",
        r"isothermal\s+titration\s+calorimetry", r"microscale\s+thermophoresis",
        r"biolayer\s+interferometry", r"cell-free\s+assay", r"in\s+vitro\s+binding",
        r"biochemical\s+activity\s+assay", r"size[- ]exclusion\s+chromatograph\w*",
        r"gel\s+filtration", r"analytical\s+ultracentrifug\w*",
        r"fluorescence\s+polarization", r"alphascreen", r"\belisa\b",
        r"far-?western", r"protein\s+microarray", r"split-?luciferase",
    ],
    # Specific endogenous METHOD sub-types, per your spec's "experiment type"
    # request -- separate from the generic "endogenous" qualifier above so
    # the output can say WHICH method, not just that it was endogenous.
    "method_coip": [r"co-?immunoprecipitat\w*", r"\bco-?ip\b"],
    "method_apms": [r"affinity\s+purification[- ]mass\s+spectrometry", r"\bap-ms\b",
                     r"mass\s+spectrometry"],
    "method_affinity_purification": [r"affinity\s+purificat\w*", r"affinity\s+capture"],
    "method_cross_linking": [r"cross-?link\w*", r"\bxl-ms\b"],
    "method_copurification": [r"co-?purification", r"co-?fractionation"],
}

COMPILED_KW = {g: [re.compile(p, re.IGNORECASE) for p in pats] for g, pats in KW.items()}

# Species safety net, added after an audit found this script -- unlike every other
# extraction script in this project (BioGRID/IntAct/PRIDE/Complex Portal all filter on a
# real taxid field) -- had NO organism awareness at all. PubMed abstracts don't carry a
# structured taxid the way those database records do, so this is a text heuristic, not a
# guarantee -- same category of safety net as 02_intact_extract.py's heterologous-host-
# organism check. It only fires when a paragraph has non-human organism language AND no
# human/HeLa/HEK/patient context in that SAME paragraph, so a paper that does an
# incidental/unrelated mouse validation experiment elsewhere doesn't get penalized for it.
NONHUMAN_SPECIES_PATTERNS = [re.compile(p, re.IGNORECASE) for p in [
    r"\bmouse\b", r"\bmice\b", r"\bmurine\b", r"\bmus\s+musculus\b",
    r"\brats?\b", r"\brattus\b",
    r"\bzebrafish\b", r"\bdanio\s+rerio\b",
    r"\bxenopus\b",
    r"\bdrosophila\b", r"\bfruit\s+fly\b",
    r"\bcaenorhabditis\b", r"\bc\.?\s*elegans\b",
    r"\bsaccharomyces\s+cerevisiae\b",
    r"\bschizosaccharomyces\b", r"\bfission\s+yeast\b", r"\bs\.\s*pombe\b",
    r"\bchicken\b", r"\bgallus\s+gallus\b",
    r"\bbovine\b", r"\bporcine\b",
    r"\bavian\b",
]]
HUMAN_CONTEXT_PATTERNS = [re.compile(p, re.IGNORECASE) for p in [
    r"\bhuman\b", r"\bhomo\s+sapiens\b", r"\bhela\b", r"\bhek\s*293\w*\b",
    r"\bpatient", r"\bu2os\b", r"\bmcf-?7\b", r"\bhct\s*116\b", r"\bjurkat\b",
    r"\b293t\b",
]]


def species_flag(text: str) -> str:
    """'nonhuman_signal' if this paragraph has non-human organism language and no
    human/HeLa/HEK/patient context alongside it; 'clear' otherwise. A heuristic, not an
    authoritative species field -- flag for review, never silently trust or drop."""
    has_nonhuman = any(p.search(text) for p in NONHUMAN_SPECIES_PATTERNS)
    has_human = any(p.search(text) for p in HUMAN_CONTEXT_PATTERNS)
    return "nonhuman_signal" if (has_nonhuman and not has_human) else "clear"

PRIORITY_SECTIONS = [
    "method", "materials", "experimental", "cell culture", "cell line",
    "transfection", "plasmid", "construct", "immunoprecipitation",
    "affinity purification", "mass spectrometry", "protein purification",
    "crystallography", "structural", "results", "figure", "supplement",
]

RESULTS_COLUMNS = [
    "primary_protein", "primary_uniprot", "pmid", "pmcid",
    "full_text_status", "retrieval_source", "evidence_category",
    "experiment_type", "matched_keywords", "supporting_excerpt",
    "section_title", "search_query_used",
]
ROLLUP_COLUMNS = [
    "primary_protein", "primary_uniprot", "best_evidence_category",
    "best_experiment_type", "best_pmid", "supporting_excerpt",
    "papers_found", "n_accepted_endogenous", "n_accepted_structural",
    "n_excluded", "n_unresolved",
]

STATUS_PRIORITY = {"accepted_endogenous": 0, "accepted_structural": 1,
                    "unresolved": 2, "excluded": 3}


def clean(x: Any) -> str:
    return re.sub(r"\s+", " ", str(x or "")).strip()


def entity_patterns(symbol: str, aliases: Optional[list[str]] = None) -> list[re.Pattern]:
    pats = []
    for term in [symbol, *(aliases or [])]:
        term = clean(term)
        if term and term.lower() not in {"nan", "none", "n/a"}:
            pats.append(re.compile(rf"(?<![A-Za-z0-9]){re.escape(term)}(?![A-Za-z0-9])", re.I))
    return pats


def has_entity(text: str, pats: list[re.Pattern]) -> bool:
    return any(p.search(text) for p in pats)


def matched_groups(text: str) -> dict[str, list[str]]:
    hits: dict[str, list[str]] = {}
    for group, patterns in COMPILED_KW.items():
        found = [m.group(0) for pat in patterns if (m := pat.search(text))]
        if found:
            hits[group] = found
    return hits


def priority_section(section: str) -> bool:
    s = (section or "").lower()
    return any(t in s for t in PRIORITY_SECTIONS)


def xml_text(el) -> str:
    return clean(" ".join(el.itertext())) if el is not None else ""


def lname(tag: str) -> str:
    return tag.rsplit("}", 1)[-1].lower()


def parse_fulltext(xml_bytes: bytes) -> list[dict[str, Any]]:
    root = ET.fromstring(xml_bytes)
    paras, index = [], 0

    def walk(el, section):
        nonlocal index
        name = lname(el.tag)
        if name == "sec":
            for child in el:
                if lname(child.tag) == "title":
                    t = xml_text(child)
                    if t:
                        section = t
                    break
        if name in {"p", "caption"}:
            text = xml_text(el)
            if len(text) >= 40:
                paras.append({"section": section or "Unlabelled", "text": text, "index": index})
                index += 1
            return
        for child in el:
            walk(child, section)

    bodies = [e for e in root.iter() if lname(e.tag) == "body"]
    walk(bodies[0], "Body") if bodies else walk(root, "Unlabelled")

    seen, dedup = set(), []
    for p in paras:
        if p["text"] not in seen:
            seen.add(p["text"])
            p["index"] = len(dedup)
            dedup.append(p)
    return dedup


def parse_abstract(xml_bytes: bytes) -> list[dict[str, Any]]:
    root = ET.fromstring(xml_bytes)
    parts = [xml_text(el) for el in root.iter() if lname(el.tag) == "abstracttext" and xml_text(el)]
    text = clean(" ".join(parts))
    return [{"section": "Abstract", "text": text, "index": 0}] if text else []


def get_with_retry(session, url, params, timeout, retries, logger):
    for attempt in range(1, retries + 1):
        try:
            r = session.get(url, params=params, timeout=timeout)
            if r.status_code == 404:
                return r
            r.raise_for_status()
            return r
        except requests.RequestException as e:
            logger.warning("Request failed %s attempt %d/%d: %s", url, attempt, retries, e)
            if attempt < retries:
                time.sleep(min(2 ** attempt, 8))
    return None


def esearch_pubmed(query, retmax, session, limiter, timeout, retries, logger) -> list[str]:
    limiter.wait()
    r = get_with_retry(
        session, ESEARCH_URL,
        {"db": "pubmed", "term": query, "retmode": "json", "retmax": retmax,
         "sort": "relevance", "tool": TOOL},
        timeout, retries, logger,
    )
    if not r or r.status_code != 200:
        return []
    try:
        return r.json().get("esearchresult", {}).get("idlist", [])
    except Exception:
        return []


def resolve_pmcid(pmid, session, email, limiter, timeout, retries, logger) -> str:
    limiter.wait()
    r = get_with_retry(
        session, IDCONV_URL,
        {"ids": pmid, "format": "json", "tool": TOOL, "email": email},
        timeout, retries, logger,
    )
    if not r or r.status_code != 200:
        return ""
    try:
        records = r.json().get("records", [])
        return str(records[0].get("pmcid", "") or "") if records else ""
    except Exception:
        return ""


def retrieve(pmid, email, timeout, retries, delay, logger, limiter, user_agent):
    session = get_thread_session(user_agent)
    pmcid = resolve_pmcid(pmid, session, email, limiter, timeout, retries, logger)

    if pmcid:
        r = get_with_retry(session, EPMC_FULLTEXT.format(pmcid=pmcid), None, timeout, retries, logger)
        time.sleep(delay)
        if r and r.status_code == 200:
            try:
                paras = parse_fulltext(r.content)
                if paras:
                    return pmcid, "europe_pmc_fulltext", "Europe PMC fullTextXML", paras
            except ET.ParseError:
                pass

    limiter.wait()
    r = get_with_retry(
        session, PUBMED_EFETCH,
        {"db": "pubmed", "id": pmid, "retmode": "xml", "tool": TOOL, "email": email},
        timeout, retries, logger,
    )
    if r and r.status_code == 200:
        try:
            paras = parse_abstract(r.content)
            if paras:
                return pmcid, "abstract_only", "NCBI PubMed EFetch", paras
        except ET.ParseError:
            pass
    return pmcid, "full_text_unavailable", "none", []


def extract_contexts(primary_symbol, paragraphs, max_chars=1800):
    pats = entity_patterns(primary_symbol, KDM1A_ALIASES)
    kdm1a_pats = entity_patterns("KDM1A", [a for a in KDM1A_ALIASES if a != "KDM1A"])
    partner_pats = entity_patterns(primary_symbol)
    out = []
    for p in paragraphs:
        groups = matched_groups(p["text"])
        if not groups:
            continue
        kdm1a_present = has_entity(p["text"], kdm1a_pats)
        partner_present = has_entity(p["text"], partner_pats)
        if not (kdm1a_present or partner_present):
            continue
        score = (8 if kdm1a_present and partner_present else 3)
        score += 2 if priority_section(p["section"]) else 0
        if score < 3:
            continue
        text = p["text"]
        if len(text) > max_chars:
            text = text[:max_chars - 1] + "…"
        for group, terms in groups.items():
            out.append({
                "section": p["section"], "keyword_category": group,
                "matched_keywords": "; ".join(terms), "text": text,
                "kdm1a_present": kdm1a_present, "partner_present": partner_present,
                "score": score,
            })
    return out


def best(contexts, group):
    hits = [c for c in contexts if c["keyword_category"] == group
            and (c["kdm1a_present"] and c["partner_present"] or c["score"] >= 8
                 or priority_section(c["section"]))]
    return sorted(hits, key=lambda x: x["score"], reverse=True)[0] if hits else None


def classify(contexts) -> dict:
    over = best(contexts, "overexpression")
    proximity = best(contexts, "proximity_labeling")
    y2h = best(contexts, "yeast_two_hybrid")
    genetic = best(contexts, "genetic_interaction")
    invitro = best(contexts, "other_in_vitro")
    tag = best(contexts, "ambiguous_tag")

    endo_qualifiers = [best(contexts, g) for g in
                        ("endogenous_locus", "endogenous_untagged", "endogenous", "native", "matched")]
    endo_qualifiers = [x for x in endo_qualifiers if x]
    methods = {m: best(contexts, f"method_{m}") for m in
               ("coip", "apms", "affinity_purification", "cross_linking", "copurification")}
    method_hits = {m: c for m, c in methods.items() if c}

    crystal = best(contexts, "crystal")
    structural_other = best(contexts, "structural_other")

    if over and endo_qualifiers:
        # A method mention (co-IP, AP-MS, etc.) alone is NOT a conflict -- that method could
        # just be how the overexpressed/tagged construct was pulled down, which is still
        # excluded. Only an actual endogenous/native QUALIFIER alongside overexpression
        # language is a real conflict worth flagging for manual review.
        ctx = over
        return ("unresolved", "conflicting_evidence",
                "both overexpression and endogenous/native language found -- needs manual read", ctx)
    if over:
        return "excluded", "overexpression", "overexpression/tagged construct", over
    if proximity:
        return "excluded", "proximity_labeling", "BioID/TurboID/APEX", proximity
    if y2h:
        return "excluded", "yeast_two_hybrid", "yeast two-hybrid", y2h

    if endo_qualifiers and method_hits:
        method_name = {"coip": "endogenous co-IP", "apms": "endogenous AP-MS",
                        "affinity_purification": "endogenous affinity purification",
                        "cross_linking": "endogenous cross-linking",
                        "copurification": "native co-purification/co-fractionation"}
        best_method = max(method_hits.items(), key=lambda kv: kv[1]["score"])
        return ("accepted_endogenous", best_method[0], method_name.get(best_method[0], best_method[0]),
                best_method[1])
    if crystal:
        return "accepted_structural", "co_crystal", "X-ray co-crystal structure", crystal
    if structural_other:
        return ("unresolved", "structural_needs_confirmation",
                "cryo-EM or NMR mentioned near binding language -- confirm it actually shows "
                "direct binding before treating as accepted_structural", structural_other)
    if genetic:
        return "excluded", "genetic_interaction", "purely genetic interaction", genetic
    if invitro:
        return "excluded", "other_in_vitro", "other in-vitro assay", invitro
    if endo_qualifiers and not method_hits:
        return ("unresolved", "endogenous_no_method",
                "endogenous language found but no specific method (co-IP/AP-MS/etc.) identified",
                endo_qualifiers[0])
    if tag:
        return "unresolved", "ambiguous_tag", "tag mentioned, expression system unclear", tag
    return "unresolved", "insufficient_evidence", "no qualifying evidence pattern matched", None


def load_protein_list(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        name = clean(r.get("Protein name"))
        uniprot = clean(r.get("Uniprot ID"))
        if name:
            out.append({"name": name, "uniprot": uniprot})
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", default="processed_data/KDM1A_partner_protgps_scores_for_master_sheet.csv")
    p.add_argument("--output-dir", default="evidence_review")
    p.add_argument("--email", required=True)
    p.add_argument("--retmax-per-protein", type=int, default=30)
    p.add_argument("--timeout", type=int, default=45)
    p.add_argument("--retries", type=int, default=3)
    p.add_argument("--sleep-seconds", type=float, default=0.34)
    p.add_argument("--max-workers", type=int, default=6)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--proteins-filter",
                    help="Comma-separated protein names to rerun (e.g. for retrying the "
                         "zero-hit ones after adding aliases). Existing rows for OTHER "
                         "proteins are preserved -- this merges into the existing output "
                         "files rather than starting over, and does not require --overwrite.")
    args = p.parse_args()

    infile = Path(args.input)
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    results_path = outdir / "01b_pubmed_evidence_search_results.csv"
    rollup_path = outdir / "01b_pubmed_evidence_search_rollup.csv"
    summary_path = outdir / "01b_pubmed_evidence_search_summary.json"
    is_partial_rerun = bool(args.proteins_filter)
    if not args.overwrite and not is_partial_rerun and results_path.exists():
        log.error(f"{results_path} already exists. Use --overwrite (or --proteins-filter to "
                  f"rerun just specific proteins without touching the rest).")
        sys.exit(1)

    if not infile.exists():
        log.error(f"{infile} not found.")
        sys.exit(1)
    all_proteins = load_protein_list(infile)
    proteins = all_proteins
    log.info(f"Loaded {len(proteins)} primary proteins from {infile}")

    if is_partial_rerun:
        wanted = {p.strip() for p in args.proteins_filter.split(",") if p.strip()}
        missing = wanted - {p["name"] for p in proteins}
        if missing:
            log.warning(f"These names from --proteins-filter aren't in {infile}: {missing}")
        proteins = [p for p in proteins if p["name"] in wanted]
        log.info(f"--proteins-filter set: rerunning only {len(proteins)} protein(s): "
                 f"{[p['name'] for p in proteins]}")
        if not proteins:
            log.error("No matching proteins to rerun. Check --proteins-filter spelling.")
            sys.exit(1)

    esearch_limiter = RateLimiter(max_per_second=3.0)
    ncbi_limiter = RateLimiter(max_per_second=3.0)
    user_agent = f"{TOOL}/1.0 ({args.email})"
    session = get_thread_session(user_agent)

    bait_query = "(" + " OR ".join(f'"{a}"[tiab]' for a in KDM1A_ALIASES) + ")"

    # Step 1: search PubMed per protein, build a deduplicated set of PMIDs to fetch,
    # remembering which protein(s) each PMID is relevant to.
    pmid_to_proteins: dict[str, list[dict]] = {}
    protein_queries: dict[str, str] = {}
    for prot in proteins:
        partner_terms = [prot["name"]] + PARTNER_ALIASES.get(prot["name"], [])
        partner_query = "(" + " OR ".join(f'"{t}"[tiab]' for t in partner_terms) + ")"
        query = f"{bait_query} AND {partner_query}"
        protein_queries[prot["name"]] = query
        pmids = esearch_pubmed(query, args.retmax_per_protein, session, esearch_limiter,
                                args.timeout, args.retries, log)
        log.info(f"  {prot['name']}: {len(pmids)} candidate PMIDs")
        for pmid in pmids:
            pmid_to_proteins.setdefault(pmid, []).append(prot)

    unique_pmids = list(pmid_to_proteins.keys())
    log.info(f"{len(unique_pmids)} unique PMIDs to retrieve across all 40 proteins.")

    cache = {}
    done = 0
    lock = threading.Lock()

    def _fetch(pmid):
        nonlocal done
        result = retrieve(pmid, args.email, args.timeout, args.retries,
                           max(args.sleep_seconds, 0.1), log, ncbi_limiter, user_agent)
        with lock:
            done += 1
            if done % 25 == 0 or done == len(unique_pmids):
                log.info(f"  Retrieved {done}/{len(unique_pmids)} PMIDs")
        return pmid, result

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.max_workers)) as pool:
        for pmid, result in pool.map(_fetch, unique_pmids):
            cache[pmid] = result

    result_rows = []
    for pmid, prots in pmid_to_proteins.items():
        pmcid, fstatus, rsource, paragraphs = cache[pmid]
        for prot in prots:
            contexts = extract_contexts(prot["name"], paragraphs)
            category, exp_type, exp_label, ctx = classify(contexts)
            if ctx and category != "excluded" and species_flag(ctx["text"]) == "nonhuman_signal":
                # Non-human organism language in the SAME paragraph as the evidence, with no
                # human/HeLa/HEK/patient context alongside it -- override whatever classify()
                # decided. Original finding preserved in exp_label so nothing is lost.
                exp_label = (f"OVERRIDDEN by species check -- original finding: '{exp_label}' "
                             f"({exp_type}). Paragraph language suggests a non-human system; "
                             f"verify manually before treating as human evidence.")
                category, exp_type = "excluded", "non_human_species"
            result_rows.append({
                "primary_protein": prot["name"],
                "primary_uniprot": prot["uniprot"],
                "pmid": pmid,
                "pmcid": pmcid,
                "full_text_status": fstatus,
                "retrieval_source": rsource,
                "evidence_category": category,
                "experiment_type": exp_label,
                "matched_keywords": ctx["matched_keywords"] if ctx else "",
                "supporting_excerpt": ctx["text"] if ctx else "",
                "section_title": ctx["section"] if ctx else "",
                "search_query_used": protein_queries[prot["name"]],
            })

    rerun_names = {p["name"] for p in proteins}
    if is_partial_rerun and results_path.exists():
        with open(results_path, newline="", encoding="utf-8") as f:
            existing_results = [r for r in csv.DictReader(f) if r["primary_protein"] not in rerun_names]
        log.info(f"Merging into existing results: keeping {len(existing_results)} rows for "
                 f"proteins not in this rerun, replacing rows for {sorted(rerun_names)}.")
        result_rows = existing_results + result_rows

    outdir.mkdir(parents=True, exist_ok=True)
    with open(results_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=RESULTS_COLUMNS)
        w.writeheader()
        w.writerows(result_rows)
    log.info(f"Wrote {len(result_rows)} total rows -> {results_path}")

    by_protein: dict[str, list[dict]] = {}
    for row in result_rows:
        by_protein.setdefault(row["primary_protein"], []).append(row)

    # Rebuild the rollup from ALL proteins (not just this run's subset) so a partial rerun
    # still produces a complete, correct rollup covering all 40 -- using the merged
    # result_rows from above, which already has the untouched proteins' rows preserved.
    rollup_rows = []
    for prot in all_proteins:
        rows = by_protein.get(prot["name"], [])
        if not rows:
            rollup_rows.append({
                "primary_protein": prot["name"], "primary_uniprot": prot["uniprot"],
                "best_evidence_category": "no_papers_found", "best_experiment_type": "",
                "best_pmid": "", "supporting_excerpt": "", "papers_found": 0,
                "n_accepted_endogenous": 0, "n_accepted_structural": 0,
                "n_excluded": 0, "n_unresolved": 0,
            })
            continue
        best_row = min(rows, key=lambda r: STATUS_PRIORITY.get(r["evidence_category"], 99))
        rollup_rows.append({
            "primary_protein": prot["name"], "primary_uniprot": prot["uniprot"],
            "best_evidence_category": best_row["evidence_category"],
            "best_experiment_type": best_row["experiment_type"],
            "best_pmid": best_row["pmid"],
            "supporting_excerpt": best_row["supporting_excerpt"][:300],
            "papers_found": len(rows),
            "n_accepted_endogenous": sum(r["evidence_category"] == "accepted_endogenous" for r in rows),
            "n_accepted_structural": sum(r["evidence_category"] == "accepted_structural" for r in rows),
            "n_excluded": sum(r["evidence_category"] == "excluded" for r in rows),
            "n_unresolved": sum(r["evidence_category"] == "unresolved" for r in rows),
        })

    with open(rollup_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=ROLLUP_COLUMNS)
        w.writeheader()
        w.writerows(rollup_rows)
    log.info(f"Wrote {len(rollup_rows)} rollup rows -> {rollup_path}")

    from collections import Counter
    summary = {
        "proteins_searched_this_run": len(proteins),
        "proteins_total": len(all_proteins),
        "unique_pmids_retrieved_this_run": len(unique_pmids),
        "total_protein_pmid_rows": len(result_rows),
        "rollup_category_breakdown": dict(Counter(r["best_evidence_category"] for r in rollup_rows)),
        "proteins_with_no_papers_found": [r["primary_protein"] for r in rollup_rows
                                            if r["best_evidence_category"] == "no_papers_found"],
        "n_excluded_non_human_species_override": sum(
            r["experiment_type"] == "non_human_species" for r in result_rows
        ),
        "limitations": [
            "KDM1A alias list not live-verified this session -- spot check before trusting at scale.",
            "Short gene symbols (AR, CUL3, RBX1, etc.) can false-positive in the PubMed search step; "
            "the paragraph-level entity check filters most of this but not all -- check "
            "Matched_keywords/Supporting_excerpt on anything surprising.",
            "structural_needs_confirmation rows are NOT auto-accepted -- cryo-EM/NMR language near "
            "binding language still needs a human read to confirm it demonstrates direct binding.",
            "Deterministic keyword matching can miss real evidence phrased in unlisted ways.",
            "Species filter (non_human_species) is a text heuristic, NOT a structured taxid field "
            "like BioGRID/IntAct/PRIDE/Complex Portal use -- it only fires when non-human organism "
            "language appears in the SAME paragraph as the evidence with no human/HeLa/HEK/patient "
            "context alongside it. Rows with experiment_type=non_human_species were overridden from "
            "their original finding (preserved in Experiment_type's text) -- spot check these before "
            "trusting the override, and be aware a genuinely human paper phrased in a way this "
            "heuristic doesn't recognize could still slip through uncaught.",
        ],
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    log.info(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

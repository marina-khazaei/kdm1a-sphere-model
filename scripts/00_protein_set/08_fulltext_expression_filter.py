#!/usr/bin/env python3
"""
08_fulltext_expression_filter.py

Deterministic full-text reviewer for unresolved BioGRID/IntAct interaction
papers. No Gemini, Claude API, OpenAI API, or other hosted LLM is used.

For each unique PMID the script:
- maps PMID to PMCID with the official PMC ID Converter API;
- retrieves open full-text XML from Europe PMC when available;
- falls back to the PubMed abstract;
- optionally reads a legally obtained local PDF;
- searches edge-relevant Methods/Results paragraphs;
- classifies explicit endogenous/native, overexpression, co-crystal,
  other in-vitro, or unresolved evidence.

Important:
- keyword absence is never proof of endogenous expression;
- tags alone are not proof of overexpression;
- AP-MS and co-IP are never direct-contact proof;
- X-ray/co-crystal hits require later PDB/manual structural verification.

FIX APPLIED (2026-07-23): EPMC_FULLTEXT was missing the required "/PMC/"
source segment in the path -- Europe PMC's RESTful API pattern is
/rest/{source}/{id}/fullTextXML, and the source segment is not optional.
Without it, every full-text request would 404 and silently fall through to
abstract-only. Test on one known-open-access PMID before a full run to
confirm this is right -- it wasn't possible to hit the live endpoint to
verify from here this session.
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
from typing import Any, Iterable, Optional

import pandas as pd
import requests

IDCONV = "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/"
EPMC_FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC/{pmcid}/fullTextXML"
PUBMED_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TOOL = "kdm1a_fulltext_filter"


class RateLimiter:
    """Thread-safe rate limiter shared across worker threads. Used specifically for
    NCBI-hosted endpoints (ID Converter, PubMed EFetch), which officially ask for no more
    than 3 requests/second -- this caps the AGGREGATE rate across all concurrent workers,
    not per-worker, so adding more workers never pushes NCBI traffic over the limit."""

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
    """One requests.Session per worker thread -- sessions aren't guaranteed safe to share
    across threads, so each thread gets its own instead of reusing a single global one."""
    if not hasattr(_thread_local, "session"):
        s = requests.Session()
        s.headers["User-Agent"] = user_agent
        _thread_local.session = s
    return _thread_local.session

ALIASES = {
    "pmid": ["publication_pmid", "pmid", "pubmed_id", "publication_source"],
    "primary": ["connected_through_primary_gene", "primary_gene", "bait_gene", "sample_connected_primaries"],
    "secondary": ["secondary_partner_gene", "secondary_gene", "partner_gene", "prey_gene", "sample_secondary_proteins"],
    "primary_uniprot": ["connected_through_primary_uniprot", "primary_uniprot", "bait_uniprot"],
    "secondary_uniprot": ["secondary_partner_uniprot", "secondary_uniprot", "partner_uniprot", "prey_uniprot"],
    "source": ["database_source", "source_database", "database"],
    "method": ["experimental_method", "experimental_system", "interaction_detection_method", "method"],
    "primary_aliases": ["primary_aliases", "bait_aliases"],
    "secondary_aliases": ["secondary_aliases", "partner_aliases", "prey_aliases"],
}


# Regex patterns (not literal phrases) -- catches word-form variants (overexpress /
# overexpressed / overexpressing / over-expression / etc.) without having to enumerate
# every inflection by hand. Case-insensitive, compiled once at module load (COMPILED_KW
# below). Expanded 2026-07-23 to broaden recall after the first run resolved only ~20% of
# rows -- widening this catches more real phrasing when full text WAS retrieved but the
# exact original phrases didn't match; it does nothing for rows where no full text was
# retrieved at all (check pmid_retrieval_summary.csv for that split).
KW = {
    "overexpression": [
        r"over-?express\w*",
        r"ectop(?:ic|ically)\s+express\w*",
        r"transient(?:ly)?\s+transfect\w*",
        r"co-?transfect\w*",
        r"transfect(?:ed|ion)?\s+with",
        r"expression\s+plasmid",
        r"plasmid\s+encoding",
        r"expression\s+vector",
        r"\bpcmv\b", r"cmv\s+promoter", r"\bpcdna\d*\b",
        r"\bpegfp\w*\b", r"\bpgex\w*\b", r"\bpet\d+[a-z]?\b",
        r"exogenous(?:ly)?\s+express\w*",
        r"supraphysiolog\w*", r"high-level\s+express\w*",
        r"overexpressed\s+(?:bait|prey)",
        r"heterologous(?:ly)?\s+express\w*",
        r"recombinant(?:ly)?\s+express\w*",
        r"bacterial(?:ly)?\s+express\w*",
        r"\be\.?\s?coli\b[^.]{0,40}express\w*",
        r"baculovirus", r"insect\s+cell\s+express\w*",
        r"lentivir\w*\s+(?:transduc\w*|deliver\w*)",
        r"retrovir\w*\s+(?:transduc\w*|deliver\w*)",
        r"adenovir\w*\s+(?:transduc\w*|deliver\w*)",
        r"stably\s+transfect\w*",
        r"nucleofect\w*",
        r"forced\s+express\w*",
        r"artificial(?:ly)?\s+elevat\w*",
    ],
    "ambiguous_tag": [
        r"flag-?tagged", r"ha-?tagged", r"myc-?tagged", r"gfp-?tagged", r"v5-?tagged",
        r"(?:6x)?his-?tagged", r"strep-?tagged", r"\bsbp-?tagged\b", r"\btap-?tagged\b",
        r"biotin-?tagged", r"mcherry-?tagged", r"mneongreen-?tagged", r"luciferase-?tagged",
        r"lentiviral\s+express\w*", r"retroviral\s+express\w*", r"inducible\s+express\w*",
        r"stable\s+transfectant", r"recombinant\s+express\w*",
        r"\bbifc\b", r"bimolecular\s+fluorescence\s+complementation",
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
        # Broad on purpose -- co-occurrence with a target protein name is enforced
        # separately (see relevant()/extract_contexts), so a bare "endogenous" near the
        # protein names is still a meaningful, non-noisy signal, not a false-positive risk.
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
        # Cryo-EM/NMR structures -- routed to the same "needs manual verification" bucket
        # as co-crystal hits, NOT auto-treated as equivalent to the co-crystal exception.
        # Whether cryo-EM/NMR should count the same way is a real methodological question
        # for your professor, not something to decide unilaterally in keyword matching.
        r"cryo-?(?:electron\s+microscopy|em)\b",
        r"nuclear\s+magnetic\s+resonance", r"\bnmr\s+structure",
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
    "interaction": [
        r"immunoprecipitat\w*", r"affinity\s+purification", r"\bap-ms\b",
        r"mass\s+spectrometry", r"western\s+blot", r"pull-?down",
        r"cross-?link\w*", r"co-?purification", r"co-?fractionation",
        r"affinity\s+capture",
    ],
}

COMPILED_KW = {
    group: [re.compile(pat, re.IGNORECASE) for pat in patterns]
    for group, patterns in KW.items()
}

PRIORITY_SECTIONS = [
    "method", "materials", "experimental", "cell culture", "cell line",
    "transfection", "plasmid", "construct", "immunoprecipitation",
    "affinity purification", "mass spectrometry", "protein purification",
    "crystallography", "structural", "results", "figure", "supplement",
]

EDGE_COLUMNS = [
    "input_row_index", "publication_pmid", "pmcid",
    "connected_through_primary_gene", "connected_through_primary_uniprot",
    "secondary_partner_gene", "secondary_partner_uniprot",
    "database_source", "experimental_method", "full_text_status",
    "retrieval_source", "expression_status", "evidence_category",
    "direct_contact_with_primary", "include_in_secondary_sphere",
    "classification_reason", "supporting_section", "matched_keywords",
    "evidence_context", "limitations",
]

CONTEXT_COLUMNS = [
    "publication_pmid", "pmcid", "connected_through_primary_gene",
    "secondary_partner_gene", "database_source", "section_title",
    "paragraph_index", "keyword_category", "matched_keywords",
    "primary_present", "secondary_present", "interaction_method_present",
    "relevance_score", "matching_paragraph", "full_text_status",
    "retrieval_source",
]


def norm_header(x: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(x).lower())


def clean(x: Any) -> str:
    return re.sub(r"\s+", " ", str(x or "")).strip()


def pmid_from(x: Any) -> str:
    m = re.search(r"\b\d{5,9}\b", clean(x))
    return m.group(0) if m else ""


def split_aliases(x: Any) -> list[str]:
    return [p.strip() for p in re.split(r"[;,|/]+", clean(x)) if p.strip()]


def detect_columns(columns: Iterable[Any], overrides: dict[str, Optional[str]]) -> dict[str, Optional[str]]:
    cols = [str(c) for c in columns]
    normalized = {}
    for c in cols:
        normalized.setdefault(norm_header(c), []).append(c)
    out = {}
    for field, choices in ALIASES.items():
        if overrides.get(field):
            if overrides[field] not in cols:
                raise ValueError(f"Override column not found: {overrides[field]}")
            out[field] = overrides[field]
            continue
        hits = []
        for a in choices:
            hits.extend(normalized.get(norm_header(a), []))
        hits = list(dict.fromkeys(hits))
        out[field] = hits[0] if len(hits) == 1 else None
    missing = [k for k in ("pmid", "primary", "secondary") if not out[k]]
    if missing:
        raise ValueError(
            f"Could not detect required columns: {missing}\n"
            f"Input columns: {cols}\n"
            "Use --pmid-column --primary-column --secondary-column."
        )
    return out


def read_table(path: Path) -> pd.DataFrame:
    low = path.name.lower()
    if low.endswith((".xlsx", ".xls")):
        return pd.read_excel(path, dtype=str)
    if low.endswith(".csv.gz"):
        return pd.read_csv(path, compression="gzip", dtype=str, keep_default_na=False)
    if low.endswith(".tsv.gz"):
        return pd.read_csv(path, sep="\t", compression="gzip", dtype=str, keep_default_na=False)
    if low.endswith(".csv"):
        return pd.read_csv(path, dtype=str, keep_default_na=False)
    if low.endswith((".tsv", ".txt")):
        return pd.read_csv(path, sep=None, engine="python", dtype=str, keep_default_na=False)
    raise ValueError("Input must be CSV, TSV, TXT, XLSX, CSV.GZ or TSV.GZ")


def entity_patterns(symbol: str, aliases: list[str]) -> list[re.Pattern]:
    pats = []
    for term in [symbol, *aliases]:
        term = clean(term)
        if term and term.lower() not in {"nan", "none", "n/a"}:
            pats.append(re.compile(rf"(?<![A-Za-z0-9]){re.escape(term)}(?![A-Za-z0-9])", re.I))
    return pats


def has_entity(text: str, pats: list[re.Pattern]) -> bool:
    return any(p.search(text) for p in pats)


def matched_groups(text: str) -> dict[str, list[str]]:
    hits: dict[str, list[str]] = {}
    for group, patterns in COMPILED_KW.items():
        found = []
        for pat in patterns:
            m = pat.search(text)
            if m:
                found.append(m.group(0))
        if found:
            hits[group] = found
    return hits


def priority_section(section: str) -> bool:
    s = section.lower()
    return any(t in s for t in PRIORITY_SECTIONS)


def xml_text(el: Optional[ET.Element]) -> str:
    return clean(" ".join(el.itertext())) if el is not None else ""


def lname(tag: str) -> str:
    return tag.rsplit("}", 1)[-1].lower()


def parse_fulltext(xml_bytes: bytes) -> list[dict[str, Any]]:
    root = ET.fromstring(xml_bytes)
    paras = []
    index = 0

    def walk(el: ET.Element, section: str) -> None:
        nonlocal index
        name = lname(el.tag)
        if name == "sec":
            for child in el:
                if lname(child.tag) == "title":
                    title = xml_text(child)
                    if title:
                        section = title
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
    if bodies:
        walk(bodies[0], "Body")
    else:
        walk(root, "Unlabelled")

    seen = set()
    dedup = []
    for p in paras:
        if p["text"] not in seen:
            seen.add(p["text"])
            p["index"] = len(dedup)
            dedup.append(p)
    return dedup


def parse_abstract(xml_bytes: bytes) -> list[dict[str, Any]]:
    root = ET.fromstring(xml_bytes)
    parts = []
    for el in root.iter():
        if lname(el.tag) == "abstracttext":
            txt = xml_text(el)
            if txt:
                parts.append(txt)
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


def resolve_pmcid(pmid, session, email, timeout, retries, logger, ncbi_limiter) -> str:
    ncbi_limiter.wait()
    r = get_with_retry(
        session, IDCONV,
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


def find_pdf(pdf_dir: Optional[Path], pmid: str, pmcid: str) -> Optional[Path]:
    if not pdf_dir or not pdf_dir.exists():
        return None
    names = [f"{pmid}.pdf", f"PMID_{pmid}.pdf"]
    if pmcid:
        names += [f"{pmcid}.pdf", f"{pmcid.lower()}.pdf"]
    for name in names:
        p = pdf_dir / name
        if p.exists():
            return p
    hits = list(pdf_dir.glob(f"*{pmid}*.pdf"))
    return hits[0] if len(hits) == 1 else None


def parse_pdf(path: Path) -> list[dict[str, Any]]:
    try:
        import fitz
    except ImportError:
        raise RuntimeError("Install local PDF support with: python3 -m pip install pymupdf")
    doc = fitz.open(path)
    paras = []
    index = 0
    for page_no, page in enumerate(doc, 1):
        for block in re.split(r"\n\s*\n+", page.get_text("text")):
            text = clean(block)
            if len(text) >= 50:
                paras.append({"section": f"PDF page {page_no}", "text": text, "index": index})
                index += 1
    return paras


def retrieve(pmid, email, pdf_dir, timeout, retries, delay, logger, ncbi_limiter, user_agent):
    # Each call gets its own thread's session (get_thread_session) rather than a shared
    # global requests.Session -- safe under ThreadPoolExecutor. Only the two NCBI-hosted
    # calls (idconv, efetch) go through ncbi_limiter, which caps the AGGREGATE rate across
    # every worker thread combined at NCBI's requested <=3 req/sec, regardless of worker
    # count. Europe PMC (EBI, not NCBI) is not subject to that limit; a small per-call
    # delay is kept there anyway out of courtesy to a free public API.
    session = get_thread_session(user_agent)
    pmcid = resolve_pmcid(pmid, session, email, timeout, retries, logger, ncbi_limiter)

    if pmcid:
        url = EPMC_FULLTEXT.format(pmcid=pmcid)
        r = get_with_retry(session, url, None, timeout, retries, logger)
        time.sleep(delay)
        if r and r.status_code == 200:
            try:
                paras = parse_fulltext(r.content)
                if paras:
                    return pmcid, "europe_pmc_fulltext", "Europe PMC fullTextXML", paras
            except ET.ParseError:
                pass

    pdf = find_pdf(pdf_dir, pmid, pmcid)
    if pdf:
        try:
            paras = parse_pdf(pdf)
            if paras:
                return pmcid, "local_pdf", str(pdf), paras
        except Exception as e:
            logger.warning("PDF failed for PMID %s: %s", pmid, e)

    ncbi_limiter.wait()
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


def extract_contexts(pmid, pmcid, primary, secondary, p_aliases, s_aliases,
                     source, status, retrieval_source, paragraphs, max_chars):
    pp = entity_patterns(primary, p_aliases)
    sp = entity_patterns(secondary, s_aliases)
    out = []
    for p in paragraphs:
        groups = matched_groups(p["text"])
        if not groups:
            continue
        p_present = has_entity(p["text"], pp)
        s_present = has_entity(p["text"], sp)
        method = "interaction" in groups
        score = (8 if p_present and s_present else 3 if p_present or s_present else 0)
        score += 3 if method else 0
        score += 2 if priority_section(p["section"]) else 0
        if score < 3:
            continue
        for group, terms in groups.items():
            if group == "interaction":
                continue
            text = p["text"]
            if len(text) > max_chars:
                text = text[:max_chars - 1] + "…"
            out.append({
                "publication_pmid": pmid,
                "pmcid": pmcid,
                "connected_through_primary_gene": primary,
                "secondary_partner_gene": secondary,
                "database_source": source,
                "section_title": p["section"],
                "paragraph_index": p["index"],
                "keyword_category": group,
                "matched_keywords": "; ".join(terms),
                "primary_present": p_present,
                "secondary_present": s_present,
                "interaction_method_present": method,
                "relevance_score": score,
                "matching_paragraph": text,
                "full_text_status": status,
                "retrieval_source": retrieval_source,
            })
    return out


def relevant(c):
    # Loosened 2026-07-23: a paragraph naming only ONE of the two proteins, sitting in a
    # Methods/Results-type section, now also qualifies -- even without an interaction-method
    # keyword in that same paragraph. Rationale: a lot of real expression-status language
    # ("expressed at endogenous levels", "transiently transfected with FLAG-tagged X") shows
    # up in a construct/cell-line paragraph that never itself names the interaction assay --
    # the assay is described elsewhere in the paper. Requiring both in one paragraph was
    # silently dropping exactly this kind of single-protein Methods paragraph. Still requires
    # at least one of the target protein names to be physically present (never keyword-only).
    return (
        (c["primary_present"] and c["secondary_present"])
        or ((c["primary_present"] or c["secondary_present"]) and c["interaction_method_present"])
        or ((c["primary_present"] or c["secondary_present"]) and priority_section(c["section_title"]))
        or c["relevance_score"] >= 7
    )


def best(contexts, group):
    hits = [c for c in contexts if c["keyword_category"] == group and relevant(c)]
    return sorted(hits, key=lambda x: x["relevance_score"], reverse=True)[0] if hits else None


def payload(status, category, direct, include, reason, ctx, limits):
    return {
        "expression_status": status,
        "evidence_category": category,
        "direct_contact_with_primary": direct,
        "include_in_secondary_sphere": include,
        "classification_reason": reason,
        "supporting_section": ctx["section_title"] if ctx else "",
        "matched_keywords": ctx["matched_keywords"] if ctx else "",
        "evidence_context": ctx["matching_paragraph"] if ctx else "",
        "limitations": limits,
    }


def classify(contexts, fulltext_status):
    over = best(contexts, "overexpression")
    elocus = best(contexts, "endogenous_locus")
    euntag = best(contexts, "endogenous_untagged")
    endo = best(contexts, "endogenous")
    native = best(contexts, "native")
    matched = best(contexts, "matched")
    crystal = best(contexts, "crystal")
    structural_other = best(contexts, "structural_other")
    invitro = best(contexts, "other_in_vitro")
    tag = best(contexts, "ambiguous_tag")

    endogenous_hits = [x for x in [elocus, euntag, endo, native, matched] if x]
    if over and endogenous_hits:
        return payload(
            "unresolved", "conflicting_expression_evidence", "unresolved", "false",
            "Both explicit overexpression and endogenous/native evidence were found for this edge.",
            over, "The specific experiment supporting the edge needs manual confirmation."
        )
    if over:
        return payload(
            "overexpression", "excluded_overexpression", "false", "false",
            "Explicit overexpression/transfection/plasmid wording was found in edge-relevant context.",
            over, "Rule-based matching cannot quantify expression abundance."
        )
    if elocus:
        return payload(
            "endogenous_locus_tagged", "accepted_endogenous_cellular_evidence", "false", "true",
            "Relevant text explicitly describes endogenous-locus or genome-edited tagging.",
            elocus, "AP-MS/co-IP association does not prove direct molecular contact."
        )
    if euntag:
        return payload(
            "endogenous_untagged", "accepted_endogenous_cellular_evidence", "false", "true",
            "Relevant text explicitly describes endogenous untagged proteins.",
            euntag, "AP-MS/co-IP association does not prove direct molecular contact."
        )
    if native:
        return payload(
            "native_material", "accepted_native_cellular_evidence", "false", "true",
            "Relevant text explicitly describes native material or native purification.",
            native, "Native co-complex evidence may still be indirect."
        )
    if matched:
        return payload(
            "matched_to_endogenous", "accepted_matched_expression_evidence", "false", "true",
            "Relevant text explicitly says expression was comparable to endogenous/physiological levels.",
            matched, "Matched abundance does not prove direct contact."
        )
    if endo:
        return payload(
            "endogenous", "accepted_endogenous_cellular_evidence", "false", "true",
            "Relevant text explicitly refers to endogenous protein or expression.",
            endo, "Exact tagging status may still be unclear."
        )
    if crystal:
        return payload(
            "not_applicable_co_crystal", "structural_contact_candidate", "unresolved",
            "pending_structural_review",
            "Edge-relevant X-ray/co-crystal wording was found.",
            crystal, "PDB chains and the physical interface must still be verified."
        )
    if structural_other:
        return payload(
            "not_applicable_structural_other", "structural_contact_candidate", "unresolved",
            "pending_structural_review",
            "Edge-relevant cryo-EM or NMR structural wording was found (not co-crystal). "
            "Routed to the same manual-review bucket as co-crystal hits, but flagged as a "
            "distinct technique -- whether cryo-EM/NMR should count under your direct-contact "
            "exception the same way co-crystal does is a methodology question for your professor, "
            "not something this script decides.",
            structural_other, "PDB/EMDB entry and the physical interface must still be verified."
        )
    if invitro:
        return payload(
            "not_applicable_in_vitro", "excluded_other_in_vitro", "unresolved", "false",
            "Only another in-vitro method was found in edge-relevant context.",
            invitro, "A separate qualifying cellular experiment could have been missed."
        )
    if tag:
        return payload(
            "unresolved", "ambiguous_tag_or_construct", "unresolved", "false",
            "A tag or construct was mentioned without enough evidence to determine expression level.",
            tag, "A tag alone is not proof of overexpression."
        )
    return payload(
        "unresolved", "insufficient_evidence", "unresolved", "false",
        "No explicit edge-relevant endogenous/native, overexpression, or qualifying co-crystal evidence was found.",
        None,
        "Only an abstract was available." if fulltext_status == "abstract_only"
        else "Available text was insufficient for deterministic classification."
    )


def save_csv(path: Path, rows: list[dict], columns: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=columns).to_csv(path, index=False, quoting=csv.QUOTE_MINIMAL)


def logger_for(outdir: Path):
    (outdir / "logs").mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("fulltext_filter")
    logger.handlers.clear()
    logger.setLevel(logging.DEBUG)
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(outdir / "logs/fulltext_expression_filter.log", mode="w")
    sh = logging.StreamHandler()
    fh.setFormatter(fmt)
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--email", required=True)
    p.add_argument("--pdf-dir")
    p.add_argument("--pmid-column")
    p.add_argument("--primary-column")
    p.add_argument("--secondary-column")
    p.add_argument("--primary-uniprot-column")
    p.add_argument("--secondary-uniprot-column")
    p.add_argument("--source-column")
    p.add_argument("--method-column")
    p.add_argument("--primary-aliases-column")
    p.add_argument("--secondary-aliases-column")
    p.add_argument("--limit-pmids", type=int)
    p.add_argument("--sleep-seconds", type=float, default=0.4)
    p.add_argument("--timeout", type=int, default=45)
    p.add_argument("--retries", type=int, default=3)
    p.add_argument("--max-context-chars", type=int, default=1800)
    p.add_argument("--max-workers", type=int, default=8,
                    help="Concurrent PMID retrieval threads. NCBI-hosted calls (idconv, "
                         "efetch) stay capped at <=3 req/sec in aggregate no matter how many "
                         "workers you set -- more workers just means more Europe PMC "
                         "full-text fetches in flight at once, which is where the real "
                         "speedup comes from.")
    p.add_argument("--inspect-only", action="store_true")
    p.add_argument("--overwrite", action="store_true")
    args = p.parse_args()

    infile = Path(args.input).expanduser().resolve()
    outdir = Path(args.output_dir).expanduser().resolve()
    pdfdir = Path(args.pdf_dir).expanduser().resolve() if args.pdf_dir else None
    log = logger_for(outdir)

    try:
        if not infile.exists():
            raise FileNotFoundError(infile)
        df = read_table(infile)
        mapping = detect_columns(df.columns, {
            "pmid": args.pmid_column, "primary": args.primary_column,
            "secondary": args.secondary_column,
            "primary_uniprot": args.primary_uniprot_column,
            "secondary_uniprot": args.secondary_uniprot_column,
            "source": args.source_column, "method": args.method_column,
            "primary_aliases": args.primary_aliases_column,
            "secondary_aliases": args.secondary_aliases_column,
        })
        print("Detected columns:")
        for k, v in mapping.items():
            print(f"  {k:20s} -> {v}")
        if args.inspect_only:
            return 0

        outputs = [
            "edge_classifications.csv", "evidence_contexts.csv",
            "accepted_endogenous.csv", "excluded_overexpression.csv",
            "structural_review.csv", "excluded_other_in_vitro.csv",
            "unresolved_manual_review.csv", "pmid_retrieval_summary.csv",
            "run_summary.json",
        ]
        if not args.overwrite:
            existing = [outdir / x for x in outputs if (outdir / x).exists()]
            if existing:
                raise FileExistsError("Use --overwrite; outputs already exist: " + ", ".join(map(str, existing)))

        df = df.copy()
        df["_row"] = range(len(df))
        df["_pmid"] = df[mapping["pmid"]].map(pmid_from)
        missing_pmids = int((df["_pmid"] == "").sum())
        df = df[df["_pmid"] != ""].copy()

        pmids = list(dict.fromkeys(df["_pmid"].tolist()))
        if args.limit_pmids:
            pmids = pmids[:args.limit_pmids]
            df = df[df["_pmid"].isin(set(pmids))].copy()

        user_agent = f"{TOOL}/1.0 ({args.email})"
        ncbi_limiter = RateLimiter(max_per_second=3.0)
        cache = {}
        done = 0
        total = len(pmids)
        progress_lock = threading.Lock()

        def _fetch(pmid):
            nonlocal done
            result = retrieve(
                pmid, args.email, pdfdir, args.timeout, args.retries,
                max(args.sleep_seconds, 0.1), log, ncbi_limiter, user_agent
            )
            with progress_lock:
                done += 1
                if done % 10 == 0 or done == total:
                    log.info("Retrieved %d/%d PMIDs", done, total)
            return pmid, result

        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.max_workers)) as pool:
            for pmid, result in pool.map(_fetch, pmids):
                cache[pmid] = result

        edge_rows = []
        context_rows = []
        for _, r in df.iterrows():
            def val(field):
                c = mapping.get(field)
                return clean(r.get(c, "")) if c else ""

            pmid = r["_pmid"]
            pmcid, fstatus, rsource, paragraphs = cache[pmid]
            primary, secondary = val("primary"), val("secondary")
            contexts = extract_contexts(
                pmid, pmcid, primary, secondary,
                split_aliases(val("primary_aliases")),
                split_aliases(val("secondary_aliases")),
                val("source"), fstatus, rsource, paragraphs, args.max_context_chars
            )
            context_rows.extend(contexts)
            result = classify(contexts, fstatus)
            edge_rows.append({
                "input_row_index": int(r["_row"]),
                "publication_pmid": pmid,
                "pmcid": pmcid,
                "connected_through_primary_gene": primary,
                "connected_through_primary_uniprot": val("primary_uniprot"),
                "secondary_partner_gene": secondary,
                "secondary_partner_uniprot": val("secondary_uniprot"),
                "database_source": val("source"),
                "experimental_method": val("method"),
                "full_text_status": fstatus,
                "retrieval_source": rsource,
                **result,
            })

        save_csv(outdir / "edge_classifications.csv", edge_rows, EDGE_COLUMNS)
        save_csv(outdir / "evidence_contexts.csv", context_rows, CONTEXT_COLUMNS)
        save_csv(outdir / "accepted_endogenous.csv",
                 [x for x in edge_rows if x["include_in_secondary_sphere"] == "true"], EDGE_COLUMNS)
        save_csv(outdir / "excluded_overexpression.csv",
                 [x for x in edge_rows if x["expression_status"] == "overexpression"], EDGE_COLUMNS)
        save_csv(outdir / "structural_review.csv",
                 [x for x in edge_rows if x["evidence_category"] == "structural_contact_candidate"], EDGE_COLUMNS)
        save_csv(outdir / "excluded_other_in_vitro.csv",
                 [x for x in edge_rows if x["evidence_category"] == "excluded_other_in_vitro"], EDGE_COLUMNS)
        save_csv(outdir / "unresolved_manual_review.csv",
                 [x for x in edge_rows if x["include_in_secondary_sphere"] == "false"
                  and x["expression_status"] not in {"overexpression", "not_applicable_in_vitro"}], EDGE_COLUMNS)

        retrieval_rows = []
        for pmid in pmids:
            pmcid, fstatus, rsource, _ = cache[pmid]
            edges = [x for x in edge_rows if x["publication_pmid"] == pmid]
            retrieval_rows.append({
                "publication_pmid": pmid, "pmcid": pmcid,
                "full_text_status": fstatus, "retrieval_source": rsource,
                "number_of_input_edges": len(edges),
                "number_of_context_matches": sum(1 for x in context_rows if x["publication_pmid"] == pmid),
                "edge_expression_statuses": "; ".join(sorted(set(x["expression_status"] for x in edges))),
            })
        save_csv(outdir / "pmid_retrieval_summary.csv", retrieval_rows, [
            "publication_pmid", "pmcid", "full_text_status", "retrieval_source",
            "number_of_input_edges", "number_of_context_matches", "edge_expression_statuses"
        ])

        # NOTE (2026-07-23 fix): the previous version of this summary only counted 4 buckets
        # (accepted / overexpression / structural_review / unresolved-by-expression_status),
        # which did NOT sum to evidence_rows_processed -- "excluded_other_in_vitro" rows have
        # expression_status "not_applicable_in_vitro", not "unresolved" or "overexpression", so
        # they were silently missing from the printed totals (this was the 188-vs-196 gap
        # Marina flagged). Every edge_row now falls into exactly one of the categories below,
        # and evidence_category_breakdown is an exhaustive tally you can sum yourself to check.
        from collections import Counter
        category_counts = dict(Counter(x["evidence_category"] for x in edge_rows))
        accepted_rows = sum(x["include_in_secondary_sphere"] == "true" for x in edge_rows)
        overexpression_rows = sum(x["expression_status"] == "overexpression" for x in edge_rows)
        structural_review_rows = sum(x["evidence_category"] == "structural_contact_candidate" for x in edge_rows)
        other_in_vitro_rows = sum(x["evidence_category"] == "excluded_other_in_vitro" for x in edge_rows)
        conflicting_rows = sum(x["evidence_category"] == "conflicting_expression_evidence" for x in edge_rows)
        ambiguous_tag_rows = sum(x["evidence_category"] == "ambiguous_tag_or_construct" for x in edge_rows)
        insufficient_evidence_rows = sum(x["evidence_category"] == "insufficient_evidence" for x in edge_rows)
        unresolved_rows = conflicting_rows + ambiguous_tag_rows + insufficient_evidence_rows
        accounted_for = (
            accepted_rows + overexpression_rows + structural_review_rows
            + other_in_vitro_rows + unresolved_rows
        )

        summary = {
            "input_rows": len(read_table(infile)),
            "rows_missing_valid_pmid": missing_pmids,
            "evidence_rows_processed": len(edge_rows),
            "unique_pmids_processed": len(pmids),
            "accepted_endogenous_rows": accepted_rows,
            "overexpression_rows": overexpression_rows,
            "structural_review_rows": structural_review_rows,
            "excluded_other_in_vitro_rows": other_in_vitro_rows,
            "unresolved_rows": unresolved_rows,
            "unresolved_breakdown": {
                "conflicting_expression_evidence": conflicting_rows,
                "ambiguous_tag_or_construct": ambiguous_tag_rows,
                "insufficient_evidence": insufficient_evidence_rows,
            },
            "evidence_category_breakdown": category_counts,
            "rows_accounted_for_check": (
                f"{accounted_for} of {len(edge_rows)} "
                f"({'OK, matches evidence_rows_processed' if accounted_for == len(edge_rows) else 'MISMATCH -- investigate'})"
            ),
            "percent_resolved": (
                round(100 * (len(edge_rows) - insufficient_evidence_rows - ambiguous_tag_rows) / len(edge_rows), 1)
                if edge_rows else 0.0
            ),
            "column_mapping": mapping,
            "limitations": [
                "Deterministic keyword/context matching is conservative and can miss unusual wording.",
                "Keyword absence is never evidence of endogenous expression.",
                "AP-MS and co-IP are never direct-contact proof.",
                "Structural candidates require PDB/manual verification.",
            ],
        }
        (outdir / "run_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(json.dumps(summary, indent=2))
        return 0
    except Exception as e:
        log.exception("Failed: %s", e)
        print(f"ERROR: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

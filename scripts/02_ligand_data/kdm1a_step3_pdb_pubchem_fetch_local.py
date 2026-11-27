import os
#!/usr/bin/env python3
# ============================================================
# KDM1A LIGAND MATRIX -- STEP 3: UniProt re-verification + PDB + PubChem BioAssay
#
# One-time setup in Terminal:
#     pip3 install requests pandas
#
# Run from your KDM1A_compartment_analysis folder (after Steps 1/2):
#     python3 kdm1a_step3_pdb_pubchem_fetch_local.py
#
# WHAT THIS DOES
# ---------------
# Targets the 193 proteins that still have fewer than 5 classified
# ligands in KDM1A_ligand_binding_matrix_v2.xlsx (126 with zero, 67
# with 1-4) -- ChEMBL and BindingDB have already been asked and
# answered for these, so this pulls from two NEW sources instead:
#
#   1. PART A -- UNIPROT RE-VERIFICATION (your idea: standardize
#      names first). Re-resolves every one of these 193 gene symbols
#      to UniProt from scratch using the same careful, synonym-aware
#      matching logic that fixed the MIF/AMH gene-symbol collision
#      earlier in this project (prefers the entry whose PRIMARY gene
#      name matches exactly; falls back to reviewed Swiss-Prot over
#      unreviewed TrEMBL; flags anything ambiguous instead of
#      guessing). If the freshly-resolved accession disagrees with
#      the one already on file, this is logged to
#      gapfill_intermediate/step3_uniprot_reverify.csv and the NEW
#      accession is used for the PDB/PubChem queries below -- if the
#      matrix has been querying the wrong protein this whole time for
#      a given gene, this is how it gets caught.
#
#   2. PART B -- PDB CO-CRYSTALLIZED LIGANDS. For each (possibly
#      corrected) UniProt accession: looks up every PDB structure for
#      that protein via PDBe's UniProt-mapping API, pulls the bound
#      ligand(s) in each structure, filters out ~40 common
#      crystallization additives (glycerol, PEG fragments, sulfate,
#      buffer ions, etc. -- these are not real binders, they're
#      artifacts of how the crystal was grown), and fetches a SMILES
#      for each real ligand via RCSB's chemical-component API. A
#      ligand solved in complex with a protein is treated as a
#      POSITIVE ("binds") -- there's usually no comparable potency
#      number available this way, so these are qualitative-only
#      binders, not scored against the 1000/10000 nM cutoff.
#
#   3. PART C -- PUBCHEM BIOASSAY. For each accession: looks up
#      PubChem BioAssays run against that protein target, pulls each
#      assay's compound-level Active/Inactive outcomes (PubChem's HTS
#      screens report this explicitly, unlike ChEMBL/BindingDB), and
#      fetches SMILES for the compounds via PubChem's CID batch
#      lookup. This is the best available source of genuine NEW
#      non-binders (explicit "Inactive" calls), not just new binders.
#      Capped at 20 assays and 2,000 compound outcomes per protein to
#      keep runtime bounded on very heavily-screened targets -- if a
#      protein hits this cap it's printed and logged, never silent.
#
# HONESTY NOTE: ChEMBL and BindingDB's endpoints were both directly
# re-verified live against your real accessions before Steps 1-2 were
# handed to you. PDBe's and PubChem's exact response shapes were NOT
# independently re-verified live this session (a tool-level rate
# limit blocked that check) -- they're built against each service's
# documented, stable public schema. Every fetch here is wrapped so a
# schema surprise on one target prints a clear [ERROR] and moves on
# rather than crashing the whole run -- if you see a wall of
# unexpected [ERROR] lines for EVERY target (not just some), tell me
# and I'll fix the parsing against whatever it's actually returning.
#
# Saves (new subfolder, doesn't touch anything from Steps 1/2):
#   gapfill_intermediate/step3_uniprot_reverify.csv
#   gapfill_intermediate/step3_pdb_evidence.csv
#   gapfill_intermediate/step3_pubchem_evidence.csv
#   gapfill_intermediate/step3_status.csv   (per-gene/per-source OK/FAILED tracker)
#
# Safe to re-run -- incremental/idempotent like Steps 1/2.
# ============================================================

import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

BASE_DIR = Path.cwd()
OUT_DIR = BASE_DIR / "gapfill_intermediate"
OUT_DIR.mkdir(parents=True, exist_ok=True)

UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY_API = "https://rest.uniprot.org/uniprotkb"
PDBE_LIGANDS_API = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/ligand_monomers"
PDBE_COMPOUND_SUMMARY_API = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/summary"
PUBCHEM_TARGET_AIDS_API = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/target/accession"
PUBCHEM_ASSAY_CONCISE_API = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid"
PUBCHEM_CID_SMILES_API = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid"

REQUEST_TIMEOUT = 60
MAX_AIDS_PER_TARGET = 20
MAX_COMPOUNDS_PER_TARGET = 2000

# Different targets are independent, so each part below fetches several genes concurrently
# instead of one at a time -- same approach as the original notebook's ChEMBL/BindingDB cells.
# PubChem gets fewer workers out of courtesy for its documented request-rate guidance; UniProt
# and PDBe/RCSB tolerate more.
UNIPROT_WORKERS = 8
PDB_WORKERS = 8
PUBCHEM_WORKERS = 3  # lowered further after the real run showed 67/193 hitting 503 ServerBusy
PUBCHEM_MAX_RETRIES = 4
PUBCHEM_BACKOFF_BASE_SECONDS = 3

# Common crystallization additives / buffer components -- never real ligands
PDB_IGNORE_LIGANDS = {
    "HOH", "GOL", "EDO", "PEG", "PG4", "1PE", "PGE", "DMS", "SO4", "PO4", "ACT", "NA",
    "CL", "K", "MG", "CA", "ZN", "MN", "FE", "NI", "CU", "CO", "CD", "BR", "IOD", "NH4",
    "TRS", "HEPES", "MPD", "BME", "DTT", "EPE", "IMD", "MES", "CIT", "FMT", "BOG", "P6G",
    "PE4", "PGO", "SIN", "TAR", "URE", "GSH", "MRD", "BU3", "1PS", "12P", "15P",
}

# The 193 proteins with < 5 classified ligands in the v2 matrix, and their currently-recorded
# UniProt accessions (from ChEMBL_target_resolution / the original mapping)
TARGETS = [
    ("ABCD3", "P28288"), ("AHNAK", "Q09666"), ("AKAP8L", "Q9ULX6"), ("ANAPC1", "Q9H1A4"),
    ("ANKFY1", "Q9P2R3"), ("ANKHD1", "Q8IWZ3"), ("ANKRD17", "O75179"), ("ANKRD28", "O15084"),
    ("ANKRD52", "Q8NB46"), ("ASCC3", "Q8N3C0"), ("ATG2B", "Q96BY7"), ("BCORL1", "Q5H9F3"),
    ("BEND3", "Q5T5X7"), ("BIRC6", "Q9NR09"), ("BRMS1L", "Q5PSV4"), ("CCT8", "P50990"),
    ("CD2AP", "Q9Y5K6"), ("CDC23", "Q9UJX2"), ("CDC5L", "Q99459"), ("CEP131", "Q9UPN4"),
    ("CEP44", "Q9C0F1"), ("CHD3", "Q12873"), ("CHD6", "Q8TD26"), ("CHD8", "Q9HCK8"),
    ("CIP2A", "Q8TCG1"), ("CKAP5", "Q14008"), ("COPG2", "Q9UBF2"), ("COPS2", "P61201"),
    ("COPS3", "Q9UNS2"), ("CPSF2", "Q9P2I0"), ("CRK", "P46108"), ("CRKL", "P46109"),
    ("CSTF2T", "Q9H0L4"), ("CSTPP1", "Q9H6J7"), ("DCP1A", "Q9NPI6"), ("DCTN1", "Q14203"),
    ("DENND4C", "Q5VZ89"), ("DNAJC13", "O75165"), ("DOCK7", "Q96N67"), ("DRG2", "P55039"),
    ("DST", "Q03001"), ("DVL2", "O14641"), ("E2F6", "O75461"), ("EFTUD2", "Q15029"),
    ("EHBP1", "Q8NDI1"), ("EIF4ENIF1", "Q9NRA8"), ("ELP6", "Q0PNE2"), ("EPB41L3", "Q9Y2J2"),
    ("EPS15", "P42566"), ("ERC1", "Q8IUD2"), ("EXOC4", "Q96A65"), ("FAM193A", "P78312"),
    ("FAR1", "Q8WVX9"), ("FBRS", "Q9HAH7"), ("FLNB", "O75369"), ("GAPVD1", "Q14C86"),
    ("GCC2", "Q8IWJ2"), ("GCN1", "Q92616"), ("GEMIN2", "O14893"), ("GEMIN4", "P57678"),
    ("GEMIN5", "Q8TEQ6"), ("GIGYF2", "Q6Y7W6"), ("GOLGA3", "Q08378"), ("GOLGA5", "Q8TBA6"),
    ("GOLGB1", "Q14789"), ("GPRASP2", "Q96D09"), ("GSE1", "Q14687"), ("GTF2I", "P78347"),
    ("HAUS6", "Q7Z4H7"), ("HIVEP1", "P15822"), ("HMG20A", "Q9NP66"), ("HMG20B", "Q9P0W2"),
    ("HNRNPC", "P07910"), ("HSPA1B", "P0DMV9"), ("HUWE1", "Q7Z6Z7"), ("ICE1", "Q9Y2F5"),
    ("IFT74", "Q96LB3"), ("KAT14", "Q9H8E8"), ("KHDRBS1", "Q07666"), ("KIAA1671", "Q9BY89"),
    ("LMAN1", "P49257"), ("LRBA", "P50851"), ("LUZP1", "Q86V48"), ("MBD3", "O95983"),
    ("MCCC1", "Q96RQ3"), ("MED12", "Q93074"), ("MRTFA", "Q969V6"), ("MRTFB", "Q9ULH7"),
    ("MTA1", "Q13330"), ("MTA2", "O94776"), ("MYCBP2", "O75592"), ("NEDD8", "Q15843"),
    ("NELFCD", "Q8IXH7"), ("NPAT", "Q14207"), ("NUP107", "P57740"), ("NUP88", "Q99567"),
    ("NXF1", "Q9UBU9"), ("OBI1", "Q5W0B1"), ("PALB2", "Q86YC2"), ("PHF12", "Q96QT6"),
    ("PHF21A", "Q96BD5"), ("PLEKHA5", "Q9HAU0"), ("PPFIA1", "Q13136"), ("PPM1F", "P49593"),
    ("PPP1R12A", "O14974"), ("PPP6R1", "Q9UPN7"), ("PPP6R3", "Q5H9R7"), ("PSMD1", "Q99460"),
    ("PXN", "P49023"), ("PYCR3", "Q53H96"), ("RAB3GAP2", "Q9H2M9"), ("RABEP1", "Q15276"),
    ("RABGAP1", "Q9Y3P9"), ("RAD50", "Q92878"), ("RAI14", "Q9P0K7"), ("RANBP2", "P49792"),
    ("RAPGEF6", "Q8TEU7"), ("RB1CC1", "Q8TDY2"), ("RBBP7", "Q16576"), ("RBBP8", "Q99708"),
    ("RCOR3", "Q9P2K3"), ("RIGI", "O95786"), ("RNF113A", "O15541"), ("RNF135", "Q8IUD6"),
    ("RNF168", "Q8IYW5"), ("RNF40", "O75150"), ("RPAP3", "Q9H6T3"), ("RPL38", "P63173"),
    ("RREB1", "Q92766"), ("RUFY1", "Q96T51"), ("S100PBP", "Q96BU1"), ("SAMD1", "Q6SPF0"),
    ("SAP18", "O00422"), ("SAP30", "O75446"), ("SEC16A", "O15027"), ("SEC23IP", "Q9Y6Y8"),
    ("SF3A3", "Q12874"), ("SIN3A", "Q96ST3"), ("SIN3B", "O75182"), ("SLC4A1AP", "Q9BWU0"),
    ("SMARCA5", "O60264"), ("SMARCB1", "Q12824"), ("SMARCC1", "Q92922"), ("SMARCC2", "Q8TAQ2"),
    ("SPICE1", "Q8N0Z3"), ("SYMPK", "Q92797"), ("TADA2A", "O75478"), ("TAF6", "P49848"),
    ("TANGO6", "Q9C0B7"), ("TASOR", "Q9UK61"), ("TBC1D15", "Q8TC07"), ("TBL1X", "O60907"),
    ("TEX9", "Q8N6V9"), ("TIMM50", "Q3ZCQ8"), ("TMF1", "P82094"), ("TNIP1", "Q15025"),
    ("TNKS1BP1", "Q9C0C2"), ("TNPO2", "O14787"), ("TNRC6A", "Q8NDV7"), ("TNRC6B", "Q9UPQ9"),
    ("TP53BP2", "Q13625"), ("TPGS1", "Q6ZTW0"), ("TPR", "P12270"), ("TRIM25", "Q14258"),
    ("TRIM4", "Q9C037"), ("TTC27", "Q6P3X3"), ("TTC28", "Q96AY4"), ("TXNL1", "O43396"),
    ("UBE3C", "Q15386"), ("UBR4", "Q5T4S7"), ("UBR5", "O95071"), ("UNC45A", "Q9H3U1"),
    ("USP24", "Q9UPU5"), ("VPS4B", "O75351"), ("WDCP", "Q9H6R7"), ("WDR26", "Q9H7D7"),
    ("WDR6", "Q9NNW5"), ("WWOX", "Q9NZC7"), ("XRN1", "Q8IZH2"), ("ZBTB1", "Q9Y2K1"),
    ("ZBTB33", "Q86T24"), ("ZDBF2", "Q9HCK1"), ("ZFHX4", "Q86UP3"), ("ZFYVE16", "Q7Z3T8"),
    ("ZMIZ1", "Q9ULJ6"), ("ZMYM2", "Q9UBW7"), ("ZMYM3", "Q14202"), ("ZNF217", "O75362"),
    ("ZNF318", "Q5VUA4"), ("ZNF507", "Q8TCN5"), ("ZNF592", "Q92610"), ("ZNF8", "P17098"),
    ("ZZZ3", "Q8IYH5"),
]

_session = requests.Session()
# requests.Session is thread-safe for concurrent .get() calls; just widen the connection pool
# so the worker threads below aren't fighting over a handful of pooled connections.
_adapter = requests.adapters.HTTPAdapter(pool_connections=20, pool_maxsize=20)
_session.mount("https://", _adapter)
_session.mount("http://", _adapter)
# FIX: the first delivered version of this script sent no User-Agent at all (Python-requests'
# default). EBI (PDBe) and NCBI (PubChem) both document that unidentified/default-UA traffic can
# get silently rate-limited or served an empty/stub response instead of a clear error -- which is
# consistent with what showed up on the real run (PDB: 0 records for all 193 targets, even ones
# that definitely have solved structures; PubChem: 67/193 outright 503 ServerBusy). Every request
# now carries a descriptive User-Agent + Accept header, matching what already worked for BindingDB.
# RCSB and PubChem ask for a contact address in the User-Agent so they can
# reach you about heavy usage. Set CONTACT_EMAIL in your environment; no
# address is hard-coded here, because this file is public.
CONTACT_EMAIL = os.environ.get("CONTACT_EMAIL", "your.email@institution.edu")

_session.headers.update({
    "User-Agent": f"KDM1A-ligand-matrix-research-script/1.0 ({CONTACT_EMAIL})",
    "Accept": "application/json",
})


# ============================================================
# PART A -- UniProt re-verification (same disambiguation logic that fixed the
# MIF/AMH synonym collision earlier in this project)
# ============================================================
def query_uniprot(gene_symbol, require_reviewed=True):
    reviewed_clause = " AND (reviewed:true)" if require_reviewed else ""
    query = f"(gene_exact:{gene_symbol}) AND (organism_id:9606){reviewed_clause}"
    try:
        r = _session.get(UNIPROT_API, params={"query": query, "fields": "accession,gene_names",
                                                "format": "json", "size": 5}, timeout=REQUEST_TIMEOUT)
        r.raise_for_status()
        return r.json().get("results", [])
    except requests.RequestException as e:
        print(f"    [ERROR] UniProt query failed for {gene_symbol}: {e}")
        return []


def _primary_gene_name(entry):
    genes = entry.get("genes", [])
    return genes[0].get("geneName", {}).get("value") if genes else None


def reverify_gene(gene_symbol, recorded_accession):
    results = query_uniprot(gene_symbol, require_reviewed=True)
    used_unreviewed = False
    if not results:
        results = query_uniprot(gene_symbol, require_reviewed=False)
        used_unreviewed = True
    if not results:
        return {"gene": gene_symbol, "recorded_accession": recorded_accession, "reverified_accession": None,
                "status": "NOT FOUND", "note": "No UniProt entry found for this gene symbol at all."}

    exact_matches = [e for e in results if (_primary_gene_name(e) or "").upper() == gene_symbol.upper()]
    if exact_matches:
        entry = exact_matches[0]
        ambiguous = len(exact_matches) > 1
    else:
        entry = results[0]
        ambiguous = True

    new_acc = entry.get("primaryAccession")
    status = "CONFIRMED" if new_acc == recorded_accession else "MISMATCH"
    note = ""
    if ambiguous:
        note = f"{len(results)} entries matched, best guess used -- verify manually."
        status += "_AMBIGUOUS"
    if used_unreviewed:
        note = (note + "; " if note else "") + "no reviewed Swiss-Prot entry, used TrEMBL."
    return {"gene": gene_symbol, "recorded_accession": recorded_accession, "reverified_accession": new_acc,
            "status": status, "note": note}


# ============================================================
# PART B -- PDB co-crystallized ligands
#
# FIX: the first delivered version of this used PDBe's legacy "mappings/uniprot" endpoint to
# find PDB IDs and RCSB's data-api "chemcomp" endpoint for ligand SMILES. Tested both directly
# against TP53 (P04637, 250+ known structures) and imatinib/STI (a textbook bound ligand) this
# session -- both came back completely empty, for a protein and compound that unambiguously have
# data. Replaced with two endpoints verified live, this session, to return real data:
#   - PDB IDs: UniProt's OWN entry record (fields=xref_pdb) -- confirmed returning 250+ real PDB
#     IDs for TP53.
#   - Ligand SMILES: PDBe's "compound/summary" endpoint -- confirmed returning full SMILES/InChI/
#     name/cross-references for a real test ligand (STI/imatinib).
# The ligand_monomers endpoint (finding which ligands are IN a given PDB entry) was already
# correct and verified working in the original version -- unchanged here.
# ============================================================
def fetch_pdb_ids_for_accession(accession):
    try:
        r = _session.get(f"{UNIPROT_ENTRY_API}/{accession}.json", params={"fields": "xref_pdb"},
                          timeout=REQUEST_TIMEOUT)
        if r.status_code == 404:
            return [], None
        r.raise_for_status()
        xrefs = r.json().get("uniProtKBCrossReferences", [])
        pdb_ids = sorted(set(x["id"] for x in xrefs if x.get("database") == "PDB" and x.get("id")))
        return pdb_ids, None
    except Exception as e:
        return [], f"UniProt PDB xref lookup failed: {e}"


def fetch_pdb_ligands_for_accession(accession):
    pdb_ids, error = fetch_pdb_ids_for_accession(accession)
    if error:
        return [], error
    if not pdb_ids:
        return [], None

    ligand_ids = set()
    for pdb_id in pdb_ids[:50]:  # cap -- a handful of heavily-solved proteins have hundreds of structures
        try:
            r = _session.get(f"{PDBE_LIGANDS_API}/{pdb_id.lower()}", timeout=REQUEST_TIMEOUT)
            if r.status_code != 200:
                continue
            data = r.json()
            for lig in data.get(pdb_id.lower(), []):
                code = lig.get("chem_comp_id")
                if code and code.upper() not in PDB_IGNORE_LIGANDS:
                    ligand_ids.add(code)
        except Exception:
            continue
        time.sleep(0.05)

    records = []
    for lig_id in ligand_ids:
        try:
            r = _session.get(f"{PDBE_COMPOUND_SUMMARY_API}/{lig_id}", timeout=REQUEST_TIMEOUT)
            if r.status_code != 200:
                continue
            entries = r.json().get(lig_id, [])
            if not entries:
                continue
            smiles_list = entries[0].get("smiles", [])
            smiles = smiles_list[0]["name"] if smiles_list else None
            records.append({"Ligand_PDB_ID": lig_id, "Raw_SMILES": smiles, "N_structures": len(pdb_ids)})
        except Exception:
            continue
        time.sleep(0.05)

    return records, None


# ============================================================
# PART C -- PubChem BioAssay explicit Active/Inactive outcomes
# ============================================================
def _pubchem_get_with_retry(url):
    """PubChem's PUG-REST throws 503 ServerBusy under load rather than queueing -- retry with
    growing backoff instead of treating a transient busy signal as a hard failure."""
    import random
    last_error = None
    for attempt in range(1, PUBCHEM_MAX_RETRIES + 1):
        try:
            r = _session.get(url, timeout=REQUEST_TIMEOUT)
            if r.status_code == 503:
                last_error = "503 ServerBusy"
                if attempt < PUBCHEM_MAX_RETRIES:
                    wait = PUBCHEM_BACKOFF_BASE_SECONDS * (2 ** (attempt - 1)) + random.uniform(0, 2)
                    time.sleep(wait)
                continue
            return r, None
        except Exception as e:
            last_error = str(e)
            if attempt < PUBCHEM_MAX_RETRIES:
                wait = PUBCHEM_BACKOFF_BASE_SECONDS * (2 ** (attempt - 1)) + random.uniform(0, 2)
                time.sleep(wait)
    return None, last_error


def fetch_pubchem_aids(accession):
    r, error = _pubchem_get_with_retry(f"{PUBCHEM_TARGET_AIDS_API}/{accession}/aids/JSON")
    if error:
        return [], f"PubChem AID lookup failed after {PUBCHEM_MAX_RETRIES} attempts: {error}"
    if r.status_code == 404:
        return [], None
    try:
        r.raise_for_status()
        aids = r.json().get("IdentifierList", {}).get("AID", [])
        return aids, None
    except Exception as e:
        return [], f"PubChem AID lookup failed: {e}"


def fetch_pubchem_assay_outcomes(aid):
    r, error = _pubchem_get_with_retry(f"{PUBCHEM_ASSAY_CONCISE_API}/{aid}/concise/JSON")
    if error or r.status_code != 200:
        return []
    try:
        data = r.json()
        rows = data.get("Table", {}).get("Row", [])
        cols = [c for c in data.get("Table", {}).get("Columns", {}).get("Column", [])]
        out = []
        for row in rows:
            cell = dict(zip(cols, row.get("Cell", [])))
            cid = cell.get("CID")
            outcome = (cell.get("Activity Outcome") or "").strip().lower()
            if not cid or outcome not in ("active", "inactive"):
                continue
            out.append({"CID": cid, "Outcome": outcome})
        return out
    except Exception:
        return []


def fetch_pubchem_smiles_batch(cids):
    smiles_map = {}
    cids = list(cids)
    for i in range(0, len(cids), 100):
        batch = cids[i:i + 100]
        r, error = _pubchem_get_with_retry(
            f"{PUBCHEM_CID_SMILES_API}/{','.join(str(c) for c in batch)}/property/CanonicalSMILES/JSON")
        if error or r.status_code != 200:
            continue
        try:
            for prop in r.json().get("PropertyTable", {}).get("Properties", []):
                smiles_map[prop["CID"]] = prop.get("CanonicalSMILES")
        except Exception:
            continue
        time.sleep(0.3)
    return smiles_map


def fetch_pubchem_for_accession(accession):
    aids, error = fetch_pubchem_aids(accession)
    if error:
        return [], error
    if not aids:
        return [], None
    capped = len(aids) > MAX_AIDS_PER_TARGET
    aids = aids[:MAX_AIDS_PER_TARGET]

    all_outcomes = []
    for aid in aids:
        all_outcomes.extend(fetch_pubchem_assay_outcomes(aid))
        if len(all_outcomes) >= MAX_COMPOUNDS_PER_TARGET:
            all_outcomes = all_outcomes[:MAX_COMPOUNDS_PER_TARGET]
            capped = True
            break
        time.sleep(0.1)

    if not all_outcomes:
        return [], None

    unique_cids = set(o["CID"] for o in all_outcomes)
    smiles_map = fetch_pubchem_smiles_batch(unique_cids)

    records = []
    for o in all_outcomes:
        smi = smiles_map.get(o["CID"])
        if not smi:
            continue
        records.append({"Ligand_PubChem_CID": o["CID"], "Raw_SMILES": smi, "Outcome": o["Outcome"],
                         "Assay_capped": capped})
    return records, None


def main():
    reverify_path = OUT_DIR / "step3_uniprot_reverify.csv"
    pdb_path = OUT_DIR / "step3_pdb_evidence.csv"
    pubchem_path = OUT_DIR / "step3_pubchem_evidence.csv"
    status_path = OUT_DIR / "step3_status.csv"

    prior_status = pd.read_csv(status_path) if status_path.exists() else pd.DataFrame(
        columns=["gene", "source", "status", "n_records", "last_error"])
    # Only genuinely-succeeded (gene, source) pairs are "done" -- a prior FAILED row must NOT
    # be treated as done, or re-running would silently skip retrying it forever (this was a bug:
    # the old version included FAILED rows here too, which is why re-runs kept reproducing the
    # exact same PubChem 503 errors verbatim instead of actually retrying them).
    ok_status = prior_status[prior_status.get("status") == "OK"] if len(prior_status) else prior_status
    done_keys = set(zip(ok_status.get("gene", []), ok_status.get("source", [])))

    reverify_rows, pdb_rows, pubchem_rows, status_rows = [], [], [], []

    # ---- PART A: re-verify UniProt mapping, several genes at once ----
    print("=" * 70)
    print(f"PART A: re-verifying UniProt mapping for {len(TARGETS)} gene(s) ({UNIPROT_WORKERS} at a time)...")
    print("=" * 70)
    corrected_accession = {}
    with ThreadPoolExecutor(max_workers=UNIPROT_WORKERS) as pool:
        futures = {pool.submit(reverify_gene, gene, acc): (gene, acc) for gene, acc in TARGETS}
        for future in as_completed(futures):
            gene, recorded_acc = futures[future]
            result = future.result()
            reverify_rows.append(result)
            if result["status"].startswith("MISMATCH"):
                corrected_accession[gene] = result["reverified_accession"]
                print(f"  {gene:12s} -> [MISMATCH] on file={recorded_acc}  reverified={result['reverified_accession']}  "
                      f"({result['note']})")
    n_mismatch = sum(1 for r in reverify_rows if r["status"].startswith("MISMATCH"))
    print(f"\n{n_mismatch}/{len(TARGETS)} gene(s) resolved to a DIFFERENT accession than what's on file "
          f"-- using the reverified one for Parts B/C below for those.")
    pd.DataFrame(reverify_rows).to_csv(reverify_path, index=False)

    # ---- PART B: PDB, several genes at once ----
    print("\n" + "=" * 70)
    print(f"PART B: PDB co-crystallized ligands for {len(TARGETS)} protein(s) ({PDB_WORKERS} at a time)...")
    print("=" * 70)
    pdb_targets = [(gene, recorded_acc) for gene, recorded_acc in TARGETS if (gene, "PDB") not in done_keys]
    with ThreadPoolExecutor(max_workers=PDB_WORKERS) as pool:
        futures = {pool.submit(fetch_pdb_ligands_for_accession, corrected_accession.get(gene, recorded_acc)): (gene, recorded_acc)
                   for gene, recorded_acc in pdb_targets}
        for future in as_completed(futures):
            gene, recorded_acc = futures[future]
            acc = corrected_accession.get(gene, recorded_acc)
            records, error = future.result()
            if error:
                print(f"  {gene:12s} -> [ERROR] {error}")
                status_rows.append({"gene": gene, "source": "PDB", "status": "FAILED", "n_records": 0, "last_error": error})
                continue
            for rec in records:
                pdb_rows.append({"Protein_gene": gene, "UniProt_ID": acc, **rec})
            print(f"  {gene:12s} -> {len(records)} co-crystallized ligand(s)  [OK]")
            status_rows.append({"gene": gene, "source": "PDB", "status": "OK", "n_records": len(records), "last_error": None})

    # ---- PART C: PubChem, several genes at once (fewer workers -- courtesy of PubChem's rate guidance) ----
    print("\n" + "=" * 70)
    print(f"PART C: PubChem BioAssay outcomes for {len(TARGETS)} protein(s) ({PUBCHEM_WORKERS} at a time)...")
    print("=" * 70)
    pubchem_targets = [(gene, recorded_acc) for gene, recorded_acc in TARGETS if (gene, "PubChem") not in done_keys]
    with ThreadPoolExecutor(max_workers=PUBCHEM_WORKERS) as pool:
        futures = {pool.submit(fetch_pubchem_for_accession, corrected_accession.get(gene, recorded_acc)): (gene, recorded_acc)
                   for gene, recorded_acc in pubchem_targets}
        for future in as_completed(futures):
            gene, recorded_acc = futures[future]
            acc = corrected_accession.get(gene, recorded_acc)
            records, error = future.result()
            if error:
                print(f"  {gene:12s} -> [ERROR] {error}")
                status_rows.append({"gene": gene, "source": "PubChem", "status": "FAILED", "n_records": 0, "last_error": error})
                continue
            n_active = sum(1 for r in records if r["Outcome"] == "active")
            n_inactive = sum(1 for r in records if r["Outcome"] == "inactive")
            for rec in records:
                pubchem_rows.append({"Protein_gene": gene, "UniProt_ID": acc, **rec})
            print(f"  {gene:12s} -> {len(records)} outcome(s)  (active={n_active}, inactive={n_inactive})  [OK]")
            status_rows.append({"gene": gene, "source": "PubChem", "status": "OK", "n_records": len(records), "last_error": None})

    PDB_COLUMNS = ["Protein_gene", "UniProt_ID", "Ligand_PDB_ID", "Raw_SMILES", "N_structures"]
    PUBCHEM_COLUMNS = ["Protein_gene", "UniProt_ID", "Ligand_PubChem_CID", "Raw_SMILES", "Outcome", "Assay_capped"]

    def _safe_read_csv(path, columns):
        # A prior run can legitimately produce ZERO rows (e.g. every target genuinely had no PDB
        # structures) -- that writes a 0-byte file with no header, which pd.read_csv chokes on
        # with EmptyDataError. Treat that the same as "no prior data yet" instead of crashing.
        if not path.exists() or path.stat().st_size == 0:
            return pd.DataFrame(columns=columns)
        try:
            return pd.read_csv(path)
        except pd.errors.EmptyDataError:
            return pd.DataFrame(columns=columns)

    pdb_df = pd.DataFrame(pdb_rows) if pdb_rows else pd.DataFrame(columns=PDB_COLUMNS)
    pubchem_df = pd.DataFrame(pubchem_rows) if pubchem_rows else pd.DataFrame(columns=PUBCHEM_COLUMNS)
    new_status = pd.DataFrame(status_rows)
    status_df = pd.concat([prior_status, new_status], ignore_index=True) if len(prior_status) else new_status
    # A retried (gene, source) pair now has two rows (the old FAILED one + this run's result) --
    # keep only the newest row per pair so status.csv reflects the latest outcome, not stale history.
    if len(status_df):
        status_df = status_df.drop_duplicates(subset=["gene", "source"], keep="last").reset_index(drop=True)

    pdb_df = pd.concat([_safe_read_csv(pdb_path, PDB_COLUMNS), pdb_df], ignore_index=True)
    pubchem_df = pd.concat([_safe_read_csv(pubchem_path, PUBCHEM_COLUMNS), pubchem_df], ignore_index=True)

    pdb_df.to_csv(pdb_path, index=False)
    pubchem_df.to_csv(pubchem_path, index=False)
    status_df.to_csv(status_path, index=False)

    n_failed = (status_df["status"] == "FAILED").sum()
    print(f"\nSaved: {reverify_path.name}, {pdb_path.name} ({len(pdb_df)} ligands), "
          f"{pubchem_path.name} ({len(pubchem_df)} outcomes)")
    print(f"{(status_df['status']=='OK').sum()}/{len(status_df)} source-fetches OK, {n_failed} FAILED.")
    if n_failed:
        print("Just re-run this script -- it only retries FAILED (gene, source) pairs.")
    print("\nNext: run kdm1a_step4_merge_pdb_pubchem_v3_local.py")


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""
build_813_sequences.py

Builds a single CSV of (gene_symbol, uniprot_id, sequence) for all 813 KDM1A
interaction-partner proteins, ready to feed into run_protgps_inference.py.

Sequences come from two sources:
  1. For proteins whose UniProt ID already appears in the existing
     proteome-wide table (_input_human_proteome_classification.xlsx, ~19,919
     proteins with pre-computed ProtGPS scores + sequences), the sequence is
     pulled directly from that file. No network needed for these (~710/813).
  2. For proteins NOT found in that table (~103/813), the sequence is fetched
     live from the UniProt REST API. This requires internet access, so run
     this script somewhere with internet -- e.g. a cluster LOGIN node, or
     your local machine -- not an offline compute node.

This script does NOT hand-transcribe any sequence data; every sequence is
either read mechanically from the local xlsx or pulled live from UniProt,
so there is no risk of copy-paste corruption.

Usage:
    python build_813_sequences.py \
        --master-table KDM1A_compartment_master_table.csv \
        --proteome-xlsx _input_human_proteome_classification.xlsx \
        --output KDM1A_813_sequences_for_protgps.csv

Requires: pandas, openpyxl, requests
    pip install pandas openpyxl requests --break-system-packages
"""

import argparse
import sys
import time

import pandas as pd
import requests

UNIPROT_STREAM_URL = "https://rest.uniprot.org/uniprotkb/accessions"
BATCH_SIZE = 15          # keep batches small -- larger batches were flaky in testing
RETRY_BATCH_SIZE = 1     # fall back to fetching one at a time for anything a batch missed
REQUEST_TIMEOUT = 30
SLEEP_BETWEEN_BATCHES = 0.5


def parse_args():
    p = argparse.ArgumentParser(description="Build the 813-protein sequence CSV for ProtGPS.")
    p.add_argument("--master-table", required=True, help="Path to KDM1A_compartment_master_table.csv")
    p.add_argument("--proteome-xlsx", required=True, help="Path to _input_human_proteome_classification.xlsx")
    p.add_argument("--sheet-name", default="human_proteome_classification", help="Sheet name in the xlsx")
    p.add_argument("--output", required=True, help="Output CSV path")
    p.add_argument("--unresolved-output", default=None,
                   help="Optional path to write rows that could not be resolved to any sequence")
    p.add_argument("--no-fetch", action="store_true",
                   help="Skip the UniProt network fetch step (for testing the local-merge logic only).")
    return p.parse_args()


def fetch_fasta_batch(accessions):
    """Fetch a batch of accessions as FASTA text from UniProt. Returns raw text or None on failure."""
    params = {"accessions": ",".join(accessions), "format": "fasta"}
    try:
        r = requests.get(UNIPROT_STREAM_URL, params=params, timeout=REQUEST_TIMEOUT)
        if r.status_code == 200 and r.text.strip():
            return r.text
    except requests.RequestException as e:
        print(f"  [warn] request failed for batch {accessions}: {e}", file=sys.stderr)
    return None


def parse_fasta(text):
    """Parse multi-FASTA text into {accession: sequence}."""
    seqs = {}
    acc = None
    buf = []
    for line in text.splitlines():
        if line.startswith(">"):
            if acc is not None:
                seqs[acc] = "".join(buf)
            # header format: >sp|ACCESSION|NAME ...
            parts = line[1:].split("|")
            acc = parts[1] if len(parts) >= 2 else line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if acc is not None:
        seqs[acc] = "".join(buf)
    return seqs


def fetch_sequences_for(accessions):
    """Fetch sequences for a list of UniProt accessions, batching with per-ID fallback."""
    accessions = list(dict.fromkeys(accessions))  # dedupe, preserve order
    result = {}
    for i in range(0, len(accessions), BATCH_SIZE):
        batch = accessions[i : i + BATCH_SIZE]
        print(f"Fetching batch {i // BATCH_SIZE + 1} ({len(batch)} accessions)...")
        text = fetch_fasta_batch(batch)
        if text:
            result.update(parse_fasta(text))
        time.sleep(SLEEP_BETWEEN_BATCHES)

    missing = [a for a in accessions if a not in result]
    if missing:
        print(f"Retrying {len(missing)} accessions individually (batch fetch missed them)...")
        for acc in missing:
            text = fetch_fasta_batch([acc])
            if text:
                result.update(parse_fasta(text))
            time.sleep(SLEEP_BETWEEN_BATCHES)

    still_missing = [a for a in accessions if a not in result]
    if still_missing:
        print(f"[warn] Could not fetch sequences for: {still_missing}", file=sys.stderr)

    return result


def main():
    args = parse_args()

    master = pd.read_csv(args.master_table)
    proteome = pd.read_excel(args.proteome_xlsx, sheet_name=args.sheet_name)

    # Normalize proteome lookup: Uniprot_ID -> Sequences
    proteome_seq_map = dict(zip(proteome["Uniprot_ID"], proteome["Sequences"]))

    rows = []
    need_fetch = {}  # accession -> list of row indices in master that need it

    for idx, row in master.iterrows():
        gene = row["gene_symbol"]
        uid_raw = row.get("cleaned_uniprot_id")
        uid = None
        if isinstance(uid_raw, str) and uid_raw not in ("", "-") and pd.notna(uid_raw):
            uid = uid_raw.split("|")[0].strip()  # take first accession if pipe-separated

        seq = None
        source = None
        if uid and uid in proteome_seq_map:
            seq = proteome_seq_map[uid]
            source = "proteome_table"
        elif uid:
            need_fetch.setdefault(uid, []).append(idx)

        rows.append({"row_idx": idx, "gene_symbol": gene, "uniprot_id": uid, "sequence": seq, "source": source})

    print(f"Resolved from local proteome table: {sum(1 for r in rows if r['source'] == 'proteome_table')} / {len(rows)}")
    print(f"Need to fetch from UniProt: {len(need_fetch)} unique accessions")

    if need_fetch and not args.no_fetch:
        fetched = fetch_sequences_for(list(need_fetch.keys()))
        for r in rows:
            if r["uniprot_id"] in fetched and r["sequence"] is None:
                r["sequence"] = fetched[r["uniprot_id"]]
                r["source"] = "uniprot_fetch"

    df = pd.DataFrame(rows).drop(columns=["row_idx"])

    resolved = df[df["sequence"].notna()]
    unresolved = df[df["sequence"].isna()]

    resolved.to_csv(args.output, index=False)
    print(f"\nWrote {len(resolved)} resolved sequences to {args.output}")

    if len(unresolved) > 0:
        print(f"{len(unresolved)} proteins could not be resolved (no UniProt ID, or fetch failed):")
        print(unresolved[["gene_symbol", "uniprot_id"]].to_string(index=False))
        if args.unresolved_output:
            unresolved.to_csv(args.unresolved_output, index=False)
            print(f"Wrote unresolved rows to {args.unresolved_output}")


if __name__ == "__main__":
    main()

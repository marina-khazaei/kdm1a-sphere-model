#!/usr/bin/env python
"""
run_protgps_inference.py

Runs ProtGPS condensate-localization predictions on a CSV/TSV of protein
sequences and writes a CSV of per-compartment scores.

Usage:
    python run_protgps_inference.py \
        --protgps-dir /scratch/st-hkilgo01-1/marinakhazaei/protgps/protgps \
        --input /scratch/st-hkilgo01-1/marinakhazaei/protgps/my_813_proteins.csv \
        --id-col id --seq-col sequence \
        --output /scratch/st-hkilgo01-1/marinakhazaei/protgps/protgps_predictions.csv \
        --batch-size 1
"""

import argparse
import glob
import os
import pickle
import sys
from argparse import Namespace

import pandas as pd
import torch
from tqdm import tqdm

COMPARTMENT_CLASSES = [
    "nuclear_speckle",
    "p-body",
    "pml-bdoy",
    "post_synaptic_density",
    "stress_granule",
    "chromosome",
    "nucleolus",
    "nuclear_pore_complex",
    "cajal_body",
    "rna_granule",
    "cell_junction",
    "transcriptional",
]


def parse_args():
    p = argparse.ArgumentParser(description="Run ProtGPS inference on a batch of sequences.")
    p.add_argument("--protgps-dir", required=True, help="Path to the cloned protgps repo root.")
    p.add_argument("--input", required=True, help="Path to input CSV/TSV with sequences.")
    p.add_argument("--id-col", default="id", help="Column name for protein ID (default: id).")
    p.add_argument("--seq-col", default="sequence", help="Column name for amino-acid sequence (default: sequence).")
    p.add_argument("--sep", default=None, help="Field separator. Auto-detected from file extension if not set.")
    p.add_argument("--output", required=True, help="Path to write output CSV.")
    p.add_argument("--batch-size", type=int, default=1, help="Batch size for inference (default: 1, matches reference notebook).")
    p.add_argument("--checkpoint-args", default=None, help="Explicit path to the .args checkpoint file (auto-detected if not set).")
    p.add_argument("--checkpoint-ckpt", default=None, help="Explicit path to the .ckpt checkpoint file (auto-detected if not set).")
    return p.parse_args()


def find_checkpoint_files(protgps_dir):
    ckpt_root = os.path.join(protgps_dir, "checkpoints", "protgps")
    args_matches = glob.glob(os.path.join(ckpt_root, "**", "*.args"), recursive=True)
    ckpt_matches = glob.glob(os.path.join(ckpt_root, "**", "*.ckpt"), recursive=True)
    if not args_matches or not ckpt_matches:
        raise FileNotFoundError(
            f"Could not find .args/.ckpt files under {ckpt_root}. "
            "Did setup_protgps_env.sh finish downloading and extracting checkpoints.zip?"
        )
    return args_matches[0], ckpt_matches[0]


def load_model(protgps_dir, args_path, ckpt_path, device):
    from protgps.utils.loading import get_object

    snargs = Namespace(**pickle.load(open(args_path, "rb")))
    snargs.model_path = ckpt_path
    snargs.pretrained_hub_dir = os.path.join(protgps_dir, "checkpoints", "esm2")

    model = get_object(snargs.lightning_name, "lightning")(snargs)
    model = model.load_from_checkpoint(
        checkpoint_path=snargs.model_path,
        strict=not getattr(snargs, "relax_checkpoint_matching", False),
        **{"args": snargs},
    )
    model.eval()
    model = model.to(device)
    return model


@torch.no_grad()
def predict_condensates(model, sequences, batch_size=1, round_scores=True):
    scores = []
    for i in tqdm(range(0, len(sequences), batch_size), ncols=100, desc="Predicting"):
        batch = sequences[i : i + batch_size]
        out = model.model({"x": batch})
        s = torch.sigmoid(out["logit"]).to("cpu")
        scores.append(s)
    scores = torch.vstack(scores)
    if round_scores:
        scores = torch.round(scores, decimals=3)
    return scores


def main():
    args = parse_args()
    sys.path.append(args.protgps_dir)

    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    print(f"Using device: {device}")

    # --- Load input table ---
    sep = args.sep
    if sep is None:
        sep = "\t" if args.input.lower().endswith((".tsv", ".tab")) else ","
    df = pd.read_csv(args.input, sep=sep)

    for col in (args.id_col, args.seq_col):
        if col not in df.columns:
            raise ValueError(f"Column '{col}' not found in {args.input}. Available columns: {list(df.columns)}")

    ids = df[args.id_col].tolist()
    sequences = df[args.seq_col].astype(str).str.strip().tolist()
    print(f"Loaded {len(sequences)} sequences from {args.input}")

    # --- Load model ---
    if args.checkpoint_args and args.checkpoint_ckpt:
        args_path, ckpt_path = args.checkpoint_args, args.checkpoint_ckpt
    else:
        args_path, ckpt_path = find_checkpoint_files(args.protgps_dir)
    print(f"Using checkpoint args: {args_path}")
    print(f"Using checkpoint ckpt: {ckpt_path}")

    model = load_model(args.protgps_dir, args_path, ckpt_path, device)

    # --- Run inference ---
    scores = predict_condensates(model, sequences, batch_size=args.batch_size)

    # --- Write output ---
    out_df = pd.DataFrame({args.id_col: ids, args.seq_col: sequences})
    for j, compartment in enumerate(COMPARTMENT_CLASSES):
        out_df[f"{compartment.upper()}_Score"] = scores[:, j].tolist()

    out_df.to_csv(args.output, index=False)
    print(f"Wrote predictions for {len(out_df)} proteins to {args.output}")


if __name__ == "__main__":
    main()

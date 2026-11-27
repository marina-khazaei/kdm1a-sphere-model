#!/usr/bin/env python3
# ============================================================
# ENAMINE SCREENING -- inside-sphere (132-protein) KDM1A screen. Runs
# independently on the full raw Enamine list, same as the outside-sphere
# screen -- NOT a second stage dependent on any prior filtering step.
#
# The 132-protein model was trained via direct Python API calls
# (kdm1a132_step4_final_retrain_and_test.py -> trainer.fit(mpnn, ...)), NOT
# through the `chemprop train` CLI like the outside-sphere model -- so its
# checkpoint has no CLI-exported "best.pt" file, only the raw PyTorch
# Lightning checkpoint Lightning saved by default during training
# (kdm1a132_scafstrat_decoy_12580224/strategy_runs/final_model/
#  lightning_logs/version_0/checkpoints/epoch=5-step=1938.ckpt).
#
# This script loads that checkpoint directly via chemprop's MPNN Lightning
# module (MPNN.load_from_checkpoint restores both architecture and weights
# from what was saved during training -- no need to separately rebuild the
# model config), then runs prediction the same way step4 itself did when it
# generated FINAL_TEST_RESULTS.json.
#
# TASK COLUMN ORDER: hard-coded below from kdm1a132_trainval.csv's actual
# header (the file the model was trained on) -- this MUST match the order
# chemprop assigned each output neuron to during training, which is why
# it's pinned explicitly here rather than re-derived, to avoid any risk of
# mislabeling which column is which protein.
#
# OUTPUT FORMAT: matches the outside-sphere probability output for
# consistency (per Marina's request) -- NOTHING is filtered/gated. No
# separate "survivors" pre-filter step is used here; --smiles-csv should be
# the FULL raw Enamine list (same enamine_smiles_ids.csv used for the
# outside-sphere screen), and every compound gets scored and kept.
# Writes TWO files:
#   --output-full    -- one row per compound: smiles, enamine_id,
#                        mean_probability_all (mean across all 132
#                        proteins), wins_over_50pct (True if mean > 0.5),
#                        then one column per protein (132 total, raw
#                        predicted probability).
#   --output-summary -- smiles, enamine_id, mean_probability_all,
#                        wins_over_50pct, KDM1A_probability (the actual
#                        target of this whole project, called out
#                        separately for convenience) -- sorted descending
#                        by mean_probability_all (winners first).
#
# USAGE:
#   python3 kdm1a132_predict_inference.py \
#       --checkpoint .../checkpoints/epoch=5-step=1938.ckpt \
#       --smiles-csv enamine_smiles_ids.csv \
#       --output-full kdm1a132_full_probabilities.csv \
#       --output-summary kdm1a132_probability_summary_sorted.csv
# ============================================================
import argparse
import sys

import numpy as np
import pandas as pd
import torch

TASK_COLS = [
    "RNF113A", "ZNF217", "SMARCA5", "PPM1D", "SAP18", "RIGI", "HSPA1A", "MBD3", "HNRNPC", "VARS1",
    "CDKN1A", "DNAJA1", "TAF6", "KIF5B", "COPS2", "SMARCA2", "WDR5", "KHDRBS1", "GTF2I", "RAN",
    "SMARCB1", "RBBP4", "SF3A3", "TP53BP1", "MTA1", "TRIM25", "EFTUD2", "CHD4", "UBE3C", "RBBP5",
    "PPP6R3", "RBBP7", "OTUD7B", "RNF135", "RNF168", "HDAC1", "SMARCC2", "SYMPK", "SMARCC1", "EHMT2",
    "SIN3A", "CDC5L", "RIOK1", "TRIM4", "EHMT1", "HDAC2", "RCOR3", "EML4", "MBD2", "COPS3",
    "POLRMT", "RCOR1", "DVL2", "SEC16A", "KMT2D", "OGT", "TXNL1", "RNF40", "SIN3B", "VPS4B",
    "FLNB", "MYCBP2", "UBR5", "HSPA1B", "ARAF", "TAF1", "BCR", "ABCD3", "EPS15", "CRKL",
    "CRK", "UTRN", "PXN", "LMAN1", "LRBA", "RANBP2", "IRAK1", "CCT8", "SLC16A1", "AHNAK",
    "GOLGA3", "ACACA", "CAMK2G", "TP53BP2", "DCTN1", "RPL38", "RABEP1", "NEDD8", "DENND4C", "UBR4",
    "GIGYF2", "HUWE1", "ZBTB33", "GCC2", "NELFCD", "XRN1", "EHBP1", "TET1", "KDM2B", "TBC1D15",
    "NEK9", "RB1CC1", "RAPGEF6", "GEMIN5", "GCN1", "RAD50", "MED12", "EXOC4", "L3MBTL3", "NEK1",
    "PHF12", "MCCC1", "TNKS1BP1", "PSMD1", "WDR26", "RPAP3", "CHD8", "BIRC6", "EIF4ENIF1", "COPG2",
    "NXF1", "TBK1", "CDC23", "ZMIZ1", "KMT2B", "PPP6R1", "EPB41L3", "HDAC5", "CD2AP", "SEC23IP",
    "IKBKG", "KDM1A",
]
assert len(TASK_COLS) == 132, f"Expected 132 task columns, got {len(TASK_COLS)} -- do not proceed, order is wrong."


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--smiles-csv", required=True,
                     help="CSV with a 'smiles' column -- the FULL raw Enamine list "
                          "(e.g. enamine_smiles_ids.csv), same file used for the outside-sphere "
                          "screen. Nothing is pre-filtered; every compound gets scored.")
    ap.add_argument("--output-full", required=True,
                     help="one row per compound: smiles, enamine_id, mean_probability_all, "
                          "wins_over_50pct, then one column per protein (132 total) -- same "
                          "column layout as the outside-sphere probability output, for consistency")
    ap.add_argument("--output-summary", required=True,
                     help="smiles, enamine_id, mean_probability_all, wins_over_50pct, "
                          "KDM1A_probability -- sorted descending by mean_probability_all "
                          "(winners first); small file for picking a cutoff without opening "
                          "the full 132-column matrix")
    ap.add_argument("--threshold", type=float, default=0.5)
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--num-workers", type=int, default=0)
    args = ap.parse_args()

    from chemprop import data as cp_data, featurizers as cp_feat
    from chemprop.models import MPNN
    from lightning import pytorch as pl

    print(f"Loading checkpoint: {args.checkpoint}")
    mpnn = MPNN.load_from_checkpoint(args.checkpoint)
    mpnn.eval()

    df = pd.read_csv(args.smiles_csv)
    smiles_col = "smiles" if "smiles" in df.columns else df.columns[0]
    smis = df[smiles_col].astype(str).tolist()
    print(f"Loaded {len(smis):,} SMILES from {args.smiles_csv}")

    test_dp = [cp_data.MoleculeDatapoint.from_smi(s) for s in smis]
    test_dset = cp_data.MoleculeDataset(test_dp, cp_feat.SimpleMoleculeMolGraphFeaturizer())
    test_loader = cp_data.build_dataloader(
        test_dset, batch_size=args.batch_size, num_workers=args.num_workers, shuffle=False
    )

    trainer = pl.Trainer(
        accelerator="gpu" if torch.cuda.is_available() else "cpu",
        devices=1,
        enable_progress_bar=False,
        logger=False,
    )
    print("Running prediction...")
    raw_preds = trainer.predict(mpnn, test_loader)
    preds = torch.cat(raw_preds, dim=0).cpu().numpy()

    if preds.shape[1] != len(TASK_COLS):
        print(
            f"ERROR: model produced {preds.shape[1]} output columns, but TASK_COLS has "
            f"{len(TASK_COLS)} entries -- these MUST match or every column label below would be "
            f"wrong. Stopping rather than writing mislabeled predictions.",
            file=sys.stderr,
        )
        sys.exit(1)

    # ---- mean-first / win-flag / per-protein-column layout, matching the
    # outside-sphere probability output for consistency ----
    protein_df = pd.DataFrame(preds, columns=TASK_COLS)
    mean_all = protein_df.mean(axis=1, skipna=True)
    wins = mean_all > 0.5
    kdm1a_prob = protein_df["KDM1A"] if "KDM1A" in protein_df.columns else pd.Series(np.nan, index=protein_df.index)

    out_df = protein_df.copy()
    out_df.insert(0, "wins_over_50pct", wins.values)
    out_df.insert(0, "mean_probability_all", mean_all.values)
    out_df.insert(0, "smiles", smis)
    if "enamine_id" in df.columns:
        out_df.insert(1, "enamine_id", df["enamine_id"].tolist())
    out_df.to_csv(args.output_full, index=False)
    print(f"Wrote {args.output_full} ({len(out_df):,} rows x {preds.shape[1]} protein columns)")

    summary_df = pd.DataFrame({
        "smiles": smis,
        "mean_probability_all": mean_all.values,
        "wins_over_50pct": wins.values,
        "KDM1A_probability": kdm1a_prob.values,
    })
    if "enamine_id" in df.columns:
        summary_df.insert(1, "enamine_id", df["enamine_id"].tolist())
    summary_df = summary_df.sort_values("mean_probability_all", ascending=False)
    summary_df.to_csv(args.output_summary, index=False)
    print(f"Wrote {args.output_summary} ({len(summary_df):,} rows) -- sorted by mean_probability_all descending (winners first)")
    print(f"Compounds with mean_probability_all > 0.5 (wins_over_50pct): {int(wins.sum()):,} / {len(out_df):,}")
    print("mean_probability_all distribution:")
    print(mean_all.describe().to_string())
    if "KDM1A" in protein_df.columns:
        kdm1a_hits = (protein_df["KDM1A"] >= args.threshold).sum()
        print(f"KDM1A predicted-binder count (probability >={args.threshold}): {kdm1a_hits:,} / {len(out_df):,}")


if __name__ == "__main__":
    main()

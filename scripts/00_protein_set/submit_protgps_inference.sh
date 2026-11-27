#!/bin/bash
#SBATCH --job-name=protgps_infer
#SBATCH --account=st-hkilgo01-1-gpu
#SBATCH --time=01:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --output=protgps_infer_%j.out
#SBATCH --error=protgps_infer_%j.err

set -euo pipefail

PROJECT_DIR="/scratch/st-hkilgo01-1/marinakhazaei/protgps"
PROTGPS_REPO="$PROJECT_DIR"

# --- Produced by build_813_sequences.py; edit if you used different paths/columns ---
INPUT_CSV="$PROJECT_DIR/KDM1A_813_sequences_for_protgps.csv"
ID_COL="gene_symbol"
SEQ_COL="sequence"
# ---------------------------------------------------------------------

OUTPUT_CSV="$PROJECT_DIR/protgps_predictions_${SLURM_JOB_ID}.csv"

echo "Job started: $(date)"
echo "Hostname:    $(hostname)"
echo "Input:       $INPUT_CSV"
echo "Output:      $OUTPUT_CSV"

nvidia-smi

# Activate the conda environment created by setup_protgps_env.sh
CONDA_CMD=$(command -v mamba || command -v conda)
CONDA_BASE=$("$CONDA_CMD" info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate protgps

cd "$PROJECT_DIR"

python run_protgps_inference.py \
    --protgps-dir "$PROTGPS_REPO" \
    --input "$INPUT_CSV" \
    --id-col "$ID_COL" \
    --seq-col "$SEQ_COL" \
    --output "$OUTPUT_CSV" \
    --batch-size 1

echo "Job finished: $(date)"

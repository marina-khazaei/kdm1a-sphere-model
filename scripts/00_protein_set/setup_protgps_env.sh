#!/bin/bash
# setup_protgps_env.sh
#
# Sets up the ProtGPS environment and downloads all required model weights.
#
# IMPORTANT: Run this on a LOGIN node (bash setup_protgps_env.sh), NOT via sbatch.
# Compute nodes on most HPC clusters (including Sockeye) do not have internet
# access, and this script needs to clone repos and download files.
#
# Usage:
#   cd /scratch/st-hkilgo01-1/marinakhazaei/protgps
#   bash setup_protgps_env.sh

set -euo pipefail

PROJECT_DIR="/scratch/st-hkilgo01-1/marinakhazaei/protgps"
cd "$PROJECT_DIR"

echo "=================================================="
echo "1. Locate or install conda/mamba"
echo "=================================================="
CONDA_HOME_DIR=""

if command -v conda &> /dev/null; then
    echo "Using existing conda on PATH: $(command -v conda)"
    CONDA_HOME_DIR="$(dirname "$(dirname "$(command -v conda)")")"
else
    # conda/mamba may not be on PATH even if a Miniforge/Miniconda/Anaconda
    # install already exists (e.g. from a previous project on this cluster).
    # Check common install locations before assuming we need a fresh install.
    for loc in "$HOME/miniforge3" "$HOME/miniconda3" "$HOME/anaconda3" "$HOME/mambaforge" "$HOME/.conda"; do
        if [ -f "$loc/etc/profile.d/conda.sh" ]; then
            CONDA_HOME_DIR="$loc"
            echo "Found existing conda install at: $loc (not on PATH, sourcing it directly)"
            break
        fi
    done

    if [ -z "$CONDA_HOME_DIR" ]; then
        echo "No conda/mamba found anywhere. Installing Miniforge into \$HOME/miniforge3 ..."
        curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
        bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
        rm -f Miniforge3-Linux-x86_64.sh
        CONDA_HOME_DIR="$HOME/miniforge3"
    fi
fi

# Make sure `conda activate` works in this non-interactive shell.
# Use the known install directory directly rather than parsing command
# output -- `mamba info --base` does not reliably print just the path the
# way `conda info --base` does, which caused a bug here previously.
source "$CONDA_HOME_DIR/etc/profile.d/conda.sh"

if command -v mamba &> /dev/null; then
    CONDA_CMD=mamba
else
    CONDA_CMD=conda
fi
echo "Using $CONDA_CMD for environment creation."

echo ""
echo "=================================================="
echo "2. Clone the ProtGPS repository"
echo "=================================================="
# This project's layout is FLAT: the ProtGPS repo lives directly in
# PROJECT_DIR (not nested in a "protgps" subfolder), since that's how it
# was already cloned on this cluster. We detect that by checking for
# environment.yml, which only exists once the repo is present.
if [ ! -f "environment.yml" ]; then
    if [ -z "$(ls -A "$PROJECT_DIR" 2>/dev/null)" ]; then
        git clone https://github.com/pgmikhael/protgps.git .
    else
        echo "ERROR: $PROJECT_DIR is non-empty but has no environment.yml."
        echo "Expected either an empty directory (to clone into) or an existing"
        echo "ProtGPS checkout. Check the contents of $PROJECT_DIR and re-run."
        exit 1
    fi
else
    echo "environment.yml found -- ProtGPS repo already present in $PROJECT_DIR, skipping clone."
fi

echo ""
echo "=================================================="
echo "3. Initialize the esm git submodule"
echo "=================================================="
git submodule update --init --recursive
echo "esm submodule status:"
git submodule status

echo ""
echo "=================================================="
echo "4. Create the 'protgps' conda environment"
echo "=================================================="
if conda env list | grep -qE "^\s*protgps\s"; then
    echo "Environment 'protgps' already exists, skipping creation."
else
    $CONDA_CMD env create -f environment.yml
fi

conda activate protgps
echo "Activated environment: $(conda info --envs | grep '\*')"

echo ""
echo "=================================================="
echo "5. Download ESM2 checkpoint (esm2_t6_8M_UR50D) via torch.hub"
echo "=================================================="
python -c "
import torch
torch.hub.set_dir('checkpoints/esm2')
model, alphabet = torch.hub.load('facebookresearch/esm:main', 'esm2_t6_8M_UR50D')
print('ESM2 checkpoint downloaded to checkpoints/esm2')
"

echo ""
echo "=================================================="
echo "6. Download ProtGPS model checkpoints from Zenodo"
echo "=================================================="
mkdir -p checkpoints/protgps
if [ -z "$(ls -A checkpoints/protgps 2>/dev/null)" ]; then
    curl -L -o checkpoints_protgps.zip \
        "https://zenodo.org/records/14795445/files/checkpoints.zip?download=1"
    unzip -o checkpoints_protgps.zip -d checkpoints/protgps
    rm -f checkpoints_protgps.zip
else
    echo "checkpoints/protgps already has files, skipping download."
fi

echo ""
echo "Checkpoint files found:"
find checkpoints/protgps -maxdepth 3 -type f | head -20

echo ""
echo "=================================================="
echo "Setup complete."
echo "Environment: protgps"
echo "Repo:        $PROJECT_DIR"
echo "=================================================="

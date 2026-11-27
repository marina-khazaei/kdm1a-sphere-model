#!/bin/bash
#SBATCH --job-name=protgps_check
#SBATCH --account=st-hkilgo01-1-gpu
#SBATCH --time=00:10:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --output=protgps_check_%j.out
#SBATCH --error=protgps_check_%j.err

echo "=================================================="
echo "1. Basic job info"
echo "=================================================="
echo "Hostname:      $(hostname)"
echo "Date:          $(date)"
echo "Working dir:   $(pwd)"
echo "SLURM Job ID:  ${SLURM_JOB_ID}"

echo ""
echo "=================================================="
echo "2. Conda / Mamba availability"
echo "=================================================="
if command -v conda &> /dev/null; then
    echo "conda found: $(command -v conda)"
    conda --version
else
    echo "conda: NOT FOUND"
fi

if command -v mamba &> /dev/null; then
    echo "mamba found: $(command -v mamba)"
    mamba --version
else
    echo "mamba: NOT FOUND"
fi

echo ""
echo "=================================================="
echo "3. Available modules (conda/anaconda/miniconda/miniforge/mamba/Python/CUDA/cuDNN)"
echo "=================================================="
if command -v module &> /dev/null; then
    module avail 2>&1 | grep -iE "conda|anaconda|miniconda|miniforge|mamba|python|cuda|cudnn"
else
    echo "module command: NOT FOUND"
fi

echo ""
echo "=================================================="
echo "4. Currently loaded modules"
echo "=================================================="
if command -v module &> /dev/null; then
    module list 2>&1
else
    echo "module command: NOT FOUND"
fi

echo ""
echo "=================================================="
echo "5. Python / Python3 paths and versions"
echo "=================================================="
if command -v python &> /dev/null; then
    echo "python path:    $(command -v python)"
    echo "python version: $(python --version 2>&1)"
else
    echo "python: NOT FOUND"
fi

if command -v python3 &> /dev/null; then
    echo "python3 path:    $(command -v python3)"
    echo "python3 version: $(python3 --version 2>&1)"
else
    echo "python3: NOT FOUND"
fi

echo ""
echo "=================================================="
echo "6. GPU availability (nvidia-smi)"
echo "=================================================="
if command -v nvidia-smi &> /dev/null; then
    nvidia-smi
else
    echo "nvidia-smi: NOT FOUND"
fi

echo ""
echo "=================================================="
echo "7. environment.yml check"
echo "=================================================="
if [ -f "environment.yml" ]; then
    echo "environment.yml: FOUND at $(pwd)/environment.yml"
else
    echo "environment.yml: NOT FOUND in $(pwd)"
fi

echo ""
echo "=================================================="
echo "8. esm git submodule check"
echo "=================================================="
if [ -d "esm" ]; then
    echo "esm directory: FOUND"
    if command -v git &> /dev/null; then
        echo ""
        echo "git submodule status:"
        git submodule status 2>&1
        echo ""
        echo "git status (esm):"
        git -C esm status 2>&1
    else
        echo "git command: NOT FOUND, cannot check submodule status"
    fi
else
    echo "esm directory: NOT FOUND"
fi

echo ""
echo "=================================================="
echo "9. Common Conda locations in home directory"
echo "=================================================="
for loc in "$HOME/miniconda3" "$HOME/anaconda3" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/.conda" "$HOME/conda"; do
    if [ -d "$loc" ]; then
        echo "FOUND: $loc"
    else
        echo "not found: $loc"
    fi
done

echo ""
echo "=================================================="
echo "Environment check complete."
echo "=================================================="

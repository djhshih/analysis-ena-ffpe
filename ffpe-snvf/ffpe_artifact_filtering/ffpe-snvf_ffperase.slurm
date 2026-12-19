#!/bin/bash
#SBATCH --job-name=ena_ffperase
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --mem=256G
#SBATCH --time=0-12:00:00
#SBATCH --output=sbatch_log/%x_%j.log

# --- Environment Setup ---
source ~/.bashrc
conda activate ffperase

# --- Load Modules ---
module load gnuparallel

# --- Main ---
set -euo pipefail

cd script_ffperase
pdlazy . -j $(( SLURM_NTASKS / 1 ))

echo Complete.

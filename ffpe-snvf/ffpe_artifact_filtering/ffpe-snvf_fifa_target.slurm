#!/bin/bash
#SBATCH --job-name=ena-fifa-target
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

module load gnuparallel

set -euo pipefail

echo "Start: $(date)"
echo "SLURM_NTASKS: $SLURM_NTASKS"

cd script_fifa_target
echo "N_samples: $(ls *.sh | wc -l)"

pdlazy . -j "$SLURM_NTASKS"

echo "End: $(date)"

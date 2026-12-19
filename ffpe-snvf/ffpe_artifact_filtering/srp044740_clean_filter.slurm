#!/bin/bash
#SBATCH --job-name=ena_clean_filter
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate "${ENVNAME:?ENVNAME must be set}"

module load gnuparallel

set -euo pipefail

echo "Model: ${MODEL:?MODEL must be set}"
echo "Environment: ${ENVNAME}"
echo "Start: $(date)"

cd "srp044740_clean/script_${MODEL}"
echo "N_samples: $(ls *.sh | wc -l)"
pdlazy . -j "${JOBS:-$SLURM_NTASKS}"

echo "End: $(date)"

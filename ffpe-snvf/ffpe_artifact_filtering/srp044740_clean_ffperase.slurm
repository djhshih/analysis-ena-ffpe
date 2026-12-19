#!/bin/bash
#SBATCH --job-name=ena_clean_ffperase
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=24
#SBATCH --nodes=1
#SBATCH --mem=256G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

module load gnuparallel

set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering

echo "Preparing FFPErase scripts: $(date)"
python prepare-ffperase.py

echo "Running FFPErase scripts: $(date)"
conda activate ffperase
cd srp044740_clean/script_ffperase
pdlazy . -j "$SLURM_NTASKS"

echo "End: $(date)"

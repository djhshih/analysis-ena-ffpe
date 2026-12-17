#!/bin/bash
#SBATCH --job-name=ena_makeplots
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err
source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio
set -euo pipefail
cd /home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/eval
echo "Start: $(date)"
Rscript make-plots.R
echo "End: $(date)"

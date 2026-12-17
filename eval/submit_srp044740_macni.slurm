#!/usr/bin/env bash
#SBATCH --job-name=ena_srp044740_macni
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

set -euo pipefail

REPO_ROOT="/home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe"

echo "Start: $(date)"

echo "Removing FIFA VCFs"
find "$REPO_ROOT" -name '*.fifa.vcf' -type f -delete

echo "Building MACNI-only model tables"
cd "$REPO_ROOT/ffpe-snvf"
SKIP_MICROSEC=1 python filter_srp044740_clean.py

echo "Evaluating SRP044740 MACNI set"
cd "$REPO_ROOT/eval"
Rscript eval-srp044740-macni.R
Rscript combine_results_srp044740_macni.R
Rscript make_plots_srp044740_macni.R

echo "End: $(date)"

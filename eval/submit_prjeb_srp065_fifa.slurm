#!/usr/bin/env bash
#SBATCH --job-name=ena_prjeb_srp065_eval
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
echo "Filtering PRJEB44073 and SRP065941 FIFA results"
cd "$REPO_ROOT/ffpe-snvf"
python filter_fifa_results.py

echo "Evaluating PRJEB44073 and SRP065941"
cd "$REPO_ROOT/eval"
Rscript eval-prjeb-srp065.R
Rscript combine_results_prjeb_srp065.R
Rscript make_plots_prjeb_srp065.R
echo "End: $(date)"

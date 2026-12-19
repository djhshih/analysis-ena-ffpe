#!/bin/bash
#SBATCH --job-name=ena-fbob-rerun
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=16
#SBATCH --nodes=1
#SBATCH --mem=224G
#SBATCH --time=2-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

module load gnuparallel

set -euo pipefail

echo "Start: $(date)"

cd /home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering/script_gatk-fbob_target_rerun
echo "N_samples: $(ls *.sh | wc -l)"

pdlazy . -j "$SLURM_NTASKS"

echo "End: $(date)"

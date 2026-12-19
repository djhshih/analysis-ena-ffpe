#!/bin/bash
#SBATCH --job-name=ena_firevat_exome
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=20
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --mem=120G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate firevat

module load gnuparallel

set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering/script_firevat_exome
echo "N_scripts: $(ls firevat_*.sh | wc -l)"
pdlazy . -j "$SLURM_NTASKS"

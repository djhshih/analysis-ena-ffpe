#!/usr/bin/env bash
#SBATCH --job-name=ena_deepsomatic
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=4
#SBATCH --nodes=1
#SBATCH --mem=160G
#SBATCH --time=2-00:00:00
#SBATCH --output=/home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering/sbatch_log/%x_%j.out
#SBATCH --error=/home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering/sbatch_log/%x_%j.err

# Usage: sbatch ffpe-snvf_deepsomatic.slurm <dataset>
source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio
set -euo pipefail
DATASET="${1:?usage: sbatch ffpe-snvf_deepsomatic.slurm <dataset>}"
module load gnuparallel
module load singularity/3.8.0

cd "/home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering/script_deepsomatic_${DATASET}"

echo "Dataset: $DATASET"
echo "N_scripts: $(ls *.sh | wc -l)"
echo "Start: $(date)"
pdlazy . -j "$SLURM_NTASKS"
echo "End: $(date)"

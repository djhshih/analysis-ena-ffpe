#!/usr/bin/env bash
#SBATCH --job-name=ena_ciscall
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --array=0-4%2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --nodes=1
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=/home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering/sbatch_log/%x_%A_%a.out
#SBATCH --error=/home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe/ffpe-snvf/ffpe_artifact_filtering/sbatch_log/%x_%A_%a.err

# Run generated cisCall per-sample scripts for SRP065941, two at a time.
set -euo pipefail
date

DATASET="${1:-SRP065941}"
REPO=/home/moyukh/storage_dshihlab/repos/analysis-ena-ffpe
SCRIPT_DIR="$REPO/ffpe-snvf/ffpe_artifact_filtering/script_ciscall_${DATASET}"

mapfile -t SCRIPTS < <(find "$SCRIPT_DIR" -maxdepth 1 -name '*.sh' | sort)
if [[ ${#SCRIPTS[@]} -eq 0 ]]; then
	echo "No scripts found in $SCRIPT_DIR" >&2
	exit 1
fi

IDX="${SLURM_ARRAY_TASK_ID:-0}"
if (( IDX >= ${#SCRIPTS[@]} )); then
	echo "Array index $IDX out of range (${#SCRIPTS[@]} scripts)" >&2
	exit 1
fi

SCRIPT="${SCRIPTS[$IDX]}"
echo "Dataset : $DATASET"
echo "Script  : $SCRIPT"
echo "Threads : ${SLURM_CPUS_PER_TASK}"

mkdir -p "$REPO/ffpe-snvf/ffpe_artifact_filtering/sbatch_log"
export CISCALL_MAX_MEMORY_GB=96

bash "$SCRIPT"

date

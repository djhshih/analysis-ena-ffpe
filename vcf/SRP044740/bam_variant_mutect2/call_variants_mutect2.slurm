#!/bin/bash
#SBATCH --job-name=mutect2_srp044740       # 1. Job name
#SBATCH --mail-type=BEGIN,END,FAIL    # 2. Send email upon events (Options: NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=moyukh@hku.hk     #    Email address to receive notification
#SBATCH --partition=amd               # 3. Request a partition
#SBATCH --qos=normal                  # 4. Request a QoS
#SBATCH --ntasks=20                   # 5. Request total number of tasks (MPI workers)
#SBATCH --nodes=1                     #    Request number of node(s)
#SBATCH --mem=256G                     # 6. Request total amount of RAM
#SBATCH --time=5-00:00:00            # 7. Job execution duration limit day-hour:min:sec
#SBATCH --output=sbatch_log/%x_%j.out            # 8. Standard output log as $job_name_$job_id.out

# print the start time
date

echo -e "\nSLURM_NTASKS: $SLURM_NTASKS\n"

module load gnuparallel

# switch to proper environment
source ~/.bashrc
conda activate bio

pdlazy job -j $(($SLURM_NTASKS*2))

# print the end time
date

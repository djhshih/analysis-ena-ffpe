#!/usr/bin/env bash
#SBATCH --job-name=ena_eval        # 1. Job name
#SBATCH --mail-type=BEGIN,END,FAIL    # 2. Send email upon events (Options: NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=moyukh@hku.hk     #    Email address to receive notification
#SBATCH --partition=amd               # 3. Request a partition
#SBATCH --qos=normal                  # 4. Request a QoS
#SBATCH --ntasks=1                  # 5. Request total number of tasks (MPI workers)
#SBATCH --nodes=1                     #    Request number of node(s)
#SBATCH --mem=64G                     # 6. Request total amount of RAM
#SBATCH --time=1-00:00:00             # 7. Job execution duration limit day-hour:min:sec
#SBATCH --output=sbatch_log/%x_%j.out            # 8. Standard output log as $job_name_$job_id.out
#SBATCH --error=sbatch_log/%x_%j.err             #    Standard error log as $job_name_$job_id.err

# print the start time
date

source ~/.bashrc
conda activate bio

# bash eval-all.sh
# Rscript combine_results.R
# Rscript make-plots.R

# python mut_spec_gt_ct.py
# python mut_spec_gt.py
python mut_spec_ff.py
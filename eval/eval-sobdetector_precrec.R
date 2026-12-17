#!/usr/bin/env Rscript
source("eval_common.R")

# PRJEB44073 exome-targeted chain
run_model_eval("sobdetector", "PRJEB44073", "filtered_pass-orientation-exome", "filtered_pass-orientation-exome")
run_model_eval("sobdetector", "PRJEB44073", "filtered_pass-orientation-exome-blacklist", "filtered_pass-orientation-exome-blacklist")
run_model_eval("sobdetector", "PRJEB44073", "filtered_pass-orientation-exome-blacklist-macni", "filtered_pass-orientation-exome-blacklist-macni")
run_model_eval("sobdetector", "PRJEB44073", "filtered_pass-orientation-exome-blacklist-macni-micr1234", "filtered_pass-orientation-exome-blacklist-macni")

# SRP044740 exome-targeted chain
run_model_eval("sobdetector", "SRP044740", "filtered_pass-orientation-exome", "filtered_pass-orientation-exome")
run_model_eval("sobdetector", "SRP044740", "filtered_pass-orientation-exome-blacklist", "filtered_pass-orientation-exome-blacklist")
run_model_eval("sobdetector", "SRP044740", "filtered_pass-orientation-exome-blacklist-macni", "filtered_pass-orientation-exome-blacklist-macni")
run_model_eval("sobdetector", "SRP044740", "filtered_pass-orientation-exome-blacklist-macni-micr1234", "filtered_pass-orientation-exome-blacklist-macni")

# SRP065941 exome-targeted chain
run_model_eval("sobdetector", "SRP065941", "filtered_pass-orientation-exome", "filtered_pass-orientation-exome")
run_model_eval("sobdetector", "SRP065941", "filtered_pass-orientation-exome-blacklist", "filtered_pass-orientation-exome-blacklist")
run_model_eval("sobdetector", "SRP065941", "filtered_pass-orientation-exome-blacklist-micr1234", "filtered_pass-orientation-exome-blacklist")

# Pass-only sets (commented out for now)
# run_model_eval("sobdetector", "PRJEB44073", "filtered_pass-orientation", "filtered_pass-orientation")
# run_model_eval("sobdetector", "SRP044740", "filtered_pass-orientation", "filtered_pass-orientation")
# run_model_eval("sobdetector", "SRP065941", "filtered_pass-orientation", "filtered_pass-orientation")

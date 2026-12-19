#!/usr/bin/env Rscript
source("eval_common.R")

# SRP065941 exome-targeted chain
run_model_eval("ciscall", "SRP065941", "filtered_pass-orientation-exome", "filtered_pass-orientation-exome")
run_model_eval("ciscall", "SRP065941", "filtered_pass-orientation-exome-blacklist", "filtered_pass-orientation-exome-blacklist")
run_model_eval("ciscall", "SRP065941", "filtered_pass-orientation-exome-blacklist-micr1234", "filtered_pass-orientation-exome-blacklist")

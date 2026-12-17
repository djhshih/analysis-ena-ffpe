#!/usr/bin/env Rscript
source("eval_common.R")

models <- c(
	"mobsnvf", "vafsnvf", "sobdetector", "gatk-obmm",
	"ideafix", "ffpolish", "ffperase", "fifa", "firevat"
)

for (model_name in models) {
	run_model_eval(
		model_name = model_name,
		dataset = "SRP044740",
		ffpe_snvf_variant_set = "filtered_pass-orientation-exome-blacklist-macni",
		ground_truth_variant_set = "filtered_pass-orientation-exome-blacklist-macni"
	)
}

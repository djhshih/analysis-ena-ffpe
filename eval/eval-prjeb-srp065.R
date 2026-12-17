#!/usr/bin/env Rscript
source("eval_common.R")

models <- c(
	"mobsnvf", "vafsnvf", "sobdetector", "gatk-obmm",
	"ideafix", "ffpolish", "ffperase", "fifa", "firevat"
)

for (model_name in models) {
	run_model_eval(
		model_name = model_name,
		dataset = "PRJEB44073",
		ffpe_snvf_variant_set = "filtered_pass-orientation-exome-blacklist-macni-micr1234",
		ground_truth_variant_set = "filtered_pass-orientation-exome-blacklist-macni"
	)
	run_model_eval(
		model_name = model_name,
		dataset = "SRP065941",
		ffpe_snvf_variant_set = "filtered_pass-orientation-exome-blacklist-micr1234",
		ground_truth_variant_set = "filtered_pass-orientation-exome-blacklist"
	)
}

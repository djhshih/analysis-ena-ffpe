#!/usr/bin/env Rscript
## Combine AUC/ROC/PRC outputs for PRJEB44073 and SRP065941.
library(io)
source("../common-ffpe-snvf/R/eval.R")

eval_dirs <- c(
	"PRJEB44073/filtered_pass-orientation-exome-blacklist-macni-micr1234",
	"SRP065941/filtered_pass-orientation-exome-blacklist-micr1234"
)

models <- c(
	"all-models", "mobsnvf", "vafsnvf", "sobdetector", "gatk-obmm",
	"microsec", "ideafix", "ffpolish", "ffperase", "fifa", "firevat"
)

for (eval_dir in eval_dirs) {
	message(sprintf("\tCombining results for: %s", eval_dir))
	eval_dir <- file.path(eval_dir, "roc-prc-auc/precrec")

	message("Combining AUCs")
	auc_paths <- list.files(eval_dir, pattern = "_auc_table.tsv", recursive = TRUE, full.names = TRUE)
	auc_paths <- auc_paths[!grepl("combined", auc_paths)]
	auc <- do.call(rbind, lapply(auc_paths, read.delim))
	auc <- auc[order(auc$sample_name, auc$model), ]
	qwrite(auc, file.path(eval_dir, "combined_auc_table.tsv"))

	roc_paths <- list_coordinates(eval_dir, "_roc_coordinates")
	to_remove <- c(paste("", models, sep = "_"), "_roc_coordinates.tsv", "_prc_coordinates.tsv")
	to_remove <- c(to_remove, '_roc_coordinates.parquet', '_prc_coordinates.parquet')
	samples <- unique(sapply(roc_paths, function(i) {
		s <- basename(i)
		for (p in to_remove) s <- gsub(p, "", s, fixed = TRUE)
		s
	}, USE.NAMES = FALSE))

	for (sample in samples) {
		message(sample)
		paths <- c(list_coordinates(eval_dir, "_roc_coordinates"), list_coordinates(eval_dir, "_prc_coordinates"))
		paths <- paths[startsWith(basename(paths), paste0(sample, "_"))]

		roc_paths <- paths[grepl("_roc_coordinates\\.(tsv|parquet)$", paths)]
		roc_paths <- roc_paths[!grepl("all-models_roc_coordinates\\.(tsv|parquet)$", roc_paths)]
		roc <- do.call(rbind, lapply(roc_paths, read_coordinates))
		write_coordinates(roc, file.path(dirname(roc_paths[1]), sprintf("%s_all-models_roc_coordinates.parquet", sample)))

		prc_paths <- paths[grepl("_prc_coordinates\\.(tsv|parquet)$", paths)]
		prc_paths <- prc_paths[!grepl("all-models_prc_coordinates\\.(tsv|parquet)$", prc_paths)]
		prc <- do.call(rbind, lapply(prc_paths, read_coordinates))
		write_coordinates(prc, file.path(dirname(prc_paths[1]), sprintf("%s_all-models_prc_coordinates.parquet", sample)))
	}
}

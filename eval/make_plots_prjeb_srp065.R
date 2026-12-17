#!/usr/bin/env Rscript
## ROC/PRC plots for PRJEB44073 and SRP065941.
source("../common-ffpe-snvf/R/plot.R")
source("../common-ffpe-snvf/R/eval.R")

dset_dirs <- c(
	"PRJEB44073/filtered_pass-orientation-exome-blacklist-macni-micr1234",
	"SRP065941/filtered_pass-orientation-exome-blacklist-micr1234"
)

models <- c(
	"mobsnvf" = "MOBSNVF",
	"vafsnvf" = "VAFSNVF",
	"gatk-obmm" = "GATK-OBMM",
	"sobdetector" = "SOBDetector",
	"microsec" = "MicroSEC",
	"ideafix" = "Ideafix",
	"ffpolish" = "FFPolish",
	"ffperase" = "FFPErase",
	"fifa" = "FIFA",
	"firevat" = "FIREVAT"
)

for (dset_dir in dset_dirs) {
	message(sprintf("Processing: %s", dset_dir))
	outdir_root <- file.path(dset_dir, "plots")
	roc_coord_paths <- list_coordinates(file.path(dset_dir, "roc-prc-auc/precrec"), "all-models_roc_coordinates")
	prc_coord_paths <- list_coordinates(file.path(dset_dir, "roc-prc-auc/precrec"), "all-models_prc_coordinates")
	stopifnot(length(roc_coord_paths) == length(prc_coord_paths))
	if (length(roc_coord_paths) == 0) stop("No eval outputs found for: ", dset_dir)

	outdir <- file.path(outdir_root, "roc_prc_plots")
	dir.create(file.path(outdir, "roc"), recursive = TRUE, showWarnings = FALSE)
	dir.create(file.path(outdir, "prc"), recursive = TRUE, showWarnings = FALSE)

	for (i in seq_along(roc_coord_paths)) {
		sample_name <- match_return_sample_name(roc_coord_paths[i], prc_coord_paths[i])
		baseline_precision <- get_baseline_precision(dset_dir, sample_name)
		message(sprintf("\t %d. %s", i, sample_name))

		roc_coord <- read_coordinates(roc_coord_paths[i])
		prc_coord <- read_coordinates(prc_coord_paths[i])
		roc_coord$model <- unname(ifelse(roc_coord$model %in% names(models), models[roc_coord$model], roc_coord$model))
		prc_coord$model <- unname(ifelse(prc_coord$model %in% names(models), models[prc_coord$model], prc_coord$model))

		plots <- make_roc_prc_plot(roc_coord, prc_coord, baseline_precision = baseline_precision)
		qdraw(plots$roc_prc, file.path(outdir, paste0(sample_name, "_roc_prc_plot.pdf")), width = 13, height = 7)
		qdraw(plots$roc, file.path(outdir, "roc", paste0(sample_name, "_roc_plot.pdf")), width = 7, height = 7)
		qdraw(plots$prc, file.path(outdir, "prc", paste0(sample_name, "_prc_plot.pdf")), width = 7, height = 7)
	}
}

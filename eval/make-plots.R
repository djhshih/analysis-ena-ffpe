## This script is used to make ROC and PRC plots from the evaluation results aggregated using combine_results.R
source("../common-ffpe-snvf/R/plot.R")
source("../common-ffpe-snvf/R/eval.R")

dset_dirs <- c(
	"PRJEB44073/filtered_pass-orientation-exome-blacklist-macni-micr1234",
	"PRJEB44073/filtered_pass-orientation-exome-blacklist-macni",
	"PRJEB44073/filtered_pass-orientation-exome-blacklist",
	"PRJEB44073/filtered_pass-orientation-exome",
	"SRP044740/filtered_pass-orientation-exome-blacklist-macni-micr1234",
	"SRP044740/filtered_pass-orientation-exome-blacklist-macni",
	"SRP044740/filtered_pass-orientation-exome-blacklist",
	"SRP044740/filtered_pass-orientation-exome",
	"SRP065941/filtered_pass-orientation-exome-blacklist-micr1234",
	"SRP065941/filtered_pass-orientation-exome-blacklist",
	"SRP065941/filtered_pass-orientation-exome"
	# Pass-only sets (commented out for now)
	# "PRJEB44073/filtered_pass-orientation",
	# "SRP044740/filtered_pass-orientation",
	# "SRP065941/filtered_pass-orientation"
)

# dset_author <- c(
# 	"PRJEB8754" = "Betge15",
# 	"SRP044740" = "ENA SRP044740",
# 	"SRP065941" = "Oh15",
# 	"PRJEB44073" = "Chong21"
# )

models <- c(
	"mobsnvf" = "MOBSNVF",
	"vafsnvf" = "VAFSNVF",
	"gatk-obmm" = "GATK-LROM",
	"sobdetector" = "SOBDetector",
	"microsec" = "MicroSEC",
	"ideafix" = "Ideafix",
	"ffpolish" = "FFPolish",
	"ffperase" = "FFPErase",
	"fifa" = "FIFA",
	"gatk-fbob" = "GATK-FBOB",
	"firevat" = "FIREVAT",
	"deepsomatic" = "DeepSomatic",
	"ciscall" = "cisCall"
)

# Map factor levels through character values; indexing a named vector with a
# factor uses integer codes and silently relabels the models.
relabel_models <- function(x, mapping) {
	raw <- as.character(x)
	missing <- setdiff(unique(raw), names(mapping))
	if (length(missing) > 0) {
		stop("Unmapped model(s): ", paste(missing, collapse = ", "))
	}
	factor(unname(mapping[raw]), levels = unname(mapping))
}

for (dset_dir in dset_dirs){

	dset <- unlist(strsplit(dset_dir, "/"))[1]
	vset <- unlist(strsplit(dset_dir, "/"))[2]
	message(sprintf("Processing Dataset: %s | Variant Set: %s", dset, vset))

	## Set output directory
	outdir_root <- file.path(dset_dir, "plots")

	## Make a vector with paths to all the precrec eval objects
	roc_coord_paths <- list_coordinates(file.path(dset_dir, "roc-prc-auc/precrec"), "all-models_roc_coordinates")
	prc_coord_paths <- list_coordinates(file.path(dset_dir, "roc-prc-auc/precrec"), "all-models_prc_coordinates")

	stopifnot(length(roc_coord_paths) == length(prc_coord_paths))
	if (length(roc_coord_paths) == 0) {
		stop("No eval outputs found for: ", dset_dir)
	}

	## Create plots for each of the evaluated samples
	message("Creating ROC PRC plot for:")

	outdir <- file.path(outdir_root, "roc_prc_plots")
	dir.create(file.path(outdir, "roc"), recursive = TRUE, showWarnings = FALSE)
	dir.create(file.path(outdir, "prc"), recursive = TRUE, showWarnings = FALSE)

	# plot_title <- dset_author[[dset]]

	for (i in seq_along(roc_coord_paths)) {
		sample_name <- match_return_sample_name(roc_coord_paths[i], prc_coord_paths[i])
		baseline_precision <- get_baseline_precision(dset_dir, sample_name)
		message(sprintf("\t %d. %s", i, sample_name))

		roc_coord <- read_coordinates(roc_coord_paths[i])
		prc_coord <- read_coordinates(prc_coord_paths[i])
		roc_coord$model <- relabel_models(roc_coord$model, models)
		prc_coord$model <- relabel_models(prc_coord$model, models)

		plots <- make_roc_prc_plot(
			roc_coord, 
			prc_coord,
			baseline_precision = baseline_precision
			# title = plot_title,
			# subtitle = sample_name
		)

		qdraw(plots$roc_prc, file.path(outdir, paste0(sample_name, "_roc_prc_plot.pdf")), width = 13, height = 7)
		qdraw(plots$roc, file.path(outdir, "roc", paste0(sample_name, "_roc_plot.pdf")), width = 7, height = 7)
		qdraw(plots$prc, file.path(outdir, "prc", paste0(sample_name, "_prc_plot.pdf")), width = 7, height = 7)
	}
}


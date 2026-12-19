#!/usr/bin/env Rscript

# Shared evaluation driver for the ENA FFPE SNV-filter models.
# Per-model scripts provide the dataset and variant-set names explicitly.

project_root <- normalizePath("..", mustWork = TRUE)

source(file.path(project_root, "common-ffpe-snvf", "R", "eval.R"))

model_snvf_ext <- c(
	mobsnvf = "snv",
	vafsnvf = "snv",
	sobdetector = "snv",
	ideafix = "tsv",
	ffpolish = "tsv",
	"gatk-obmm" = "tsv",
	ffperase = "tsv",
	fifa = "tsv",
	firevat = "tsv",
	"gatk-fbob" = "tsv",
	deepsomatic = "tsv",
	ciscall = "tsv"
)

# Dataset-specific annotation and sample-selection settings.
dataset_annotations <- list(
	PRJEB44073 = list(
		file = "annot/PRJEB44073/sample-info_stage2.tsv",
		sample_name_col = "sample_alias",
		ffpe_preservation = "FFPE",
		frozen_preservation = "Frozen",
		sample_type = NULL
	),
	SRP044740 = list(
		file = "annot/SRP044740/sample-info_stage2.tsv",
		sample_name_col = "sample_name",
		ffpe_preservation = "FFPE",
		frozen_preservation = "Frozen",
		sample_type = NULL
	),
	SRP065941 = list(
		file = "annot/SRP065941/sample-annotation_stage1.tsv",
		sample_name_col = "sample_name",
		ffpe_preservation = "FFPE",
		frozen_preservation = "frozen",
		sample_type = "Tumor"
	)
)

#' Evaluate a set of FFPE tumor samples against matched frozen ground truth.
evaluate_sample_set <- function(
	ffpe_tumoral,
	model_name,
	dataset,
	ffpe_snvf_dir,
	ground_truth_dir,
	ffpe_snvf_variant_set,
	case_id_col = "case_id",
	sample_id_col = "sample_name",
	snvf_ext = "tsv"
) {

	message(sprintf(
		"Evaluating %s on Dataset: %s | Variant Set: %s",
		toupper(model_name), dataset, ffpe_snvf_variant_set
	))

	outdir_root <- file.path(project_root, "eval", dataset, ffpe_snvf_variant_set)

	# Skip samples that have no result table for this model, warning loudly.
	# The overall evaluation below therefore uses only completed samples.
	snvf_path_for <- function(sample_name) {
		file.path(ffpe_snvf_dir, model_name, sample_name,
			sprintf("%s.%s.%s", sample_name, model_name, snvf_ext))
	}
	has_snvf <- vapply(ffpe_tumoral[[sample_id_col]], function(s) file.exists(snvf_path_for(s)), logical(1))
	if (any(!has_snvf)) {
		warning(sprintf(
			"Skipping %d/%d %s samples with no result table: %s",
			sum(!has_snvf), length(has_snvf), model_name,
			paste(ffpe_tumoral[[sample_id_col]][!has_snvf], collapse = ", ")
		), call. = FALSE)
		ffpe_tumoral <- ffpe_tumoral[has_snvf, , drop = FALSE]
	}
	if (nrow(ffpe_tumoral) == 0) {
		warning(sprintf(
			"No %s result tables in %s; skipping evaluation",
			model_name, ffpe_snvf_dir
		), call. = FALSE)
		return(invisible(NULL))
	}

	for (i in seq_len(nrow(ffpe_tumoral))) {

		case_id <- as.character(ffpe_tumoral[[case_id_col]][i])
		sample_name <- as.character(ffpe_tumoral[[sample_id_col]][i])

		message(sprintf("\t%d. Processing Sample: %s", i, sample_name))

		snvf_path <- file.path(
			ffpe_snvf_dir, model_name, sample_name,
			sprintf("%s.%s.%s", sample_name, model_name, snvf_ext)
		)

		if (!file.exists(snvf_path)) {
			message(sprintf("\t\tWarning: %s SNVF does not exist at %s . Skipping", model_name, snvf_path))
			next
		}

		ground_truth_path <- file.path(
			ground_truth_dir, sample_name,
			sprintf("%s.ground-truth.tsv", sample_name)
		)
		ground_truth <- arrow::read_delim_arrow(ground_truth_path, delim = "\t")
		ground_truth$truth <- as.logical(ground_truth$truth)

		d <- preprocess_filter(arrow::read_delim_arrow(snvf_path, delim = "\t"), model_name)
		d <- merge(ground_truth, d, by = c("chrom", "pos", "ref", "alt"))

		if (nrow(d[d$truth, ]) == 0) {
			message(sprintf("\t\tNo true labels exist for %s. Skipping individual evaluation...", snvf_path))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}
		if (nrow(d[!d$truth, ]) == 0) {
			message(sprintf("\t\tNo false labels exist for %s. Skipping individual evaluation...", snvf_path))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}

		res <- evaluate_filter(d, model_name, sample_name)
		write_sample_eval(d, res, outdir_root, sample_name, model_name)
	}

	# Overall evaluation across all samples
	message("\tPerforming overall evaluation across all samples")

	all_score_truth <- do.call(
		rbind,
		lapply(ffpe_tumoral[[sample_id_col]], function(sample_name) {
			path <- file.path(
				outdir_root, "model-scores_truths", sample_name,
				scores_truth_filename(sample_name, model_name)
			)
			d <- read_scores_truth(path)
			if (is.null(d)) {
				warning(sprintf("%s was not found; excluding from overall evaluation", path), call. = FALSE)
				return(NULL)
			}
			d$alt <- as.character(d$alt)
			d$sample_name <- sample_name
			d
		})
	)

	if (is.null(all_score_truth)) {
		message("\tNo per-sample score/truth tables were available. Skipping overall evaluation.")
		return(invisible(NULL))
	}

	overall_res <- evaluate_filter(all_score_truth, model_name, "all-samples")
	write_overall_eval(all_score_truth, overall_res, outdir_root, "all-samples", model_name)

	invisible(NULL)
}

#' Run the standard evaluation for one model on one dataset/variant set.
run_model_eval <- function(
	model_name,
	dataset,
	ffpe_snvf_variant_set,
	ground_truth_variant_set,
	snvf_ext = NULL
) {
	if (is.null(snvf_ext)) {
		snvf_ext <- model_snvf_ext[[model_name]]
	}
	if (is.null(snvf_ext) || is.na(snvf_ext)) {
		stop(sprintf("No SNVF extension configured for model: %s", model_name))
	}

	annot_cfg <- dataset_annotations[[dataset]]
	if (is.null(annot_cfg)) {
		stop(sprintf("No annotation configuration for dataset: %s", dataset))
	}

	annot_table <- arrow::read_delim_arrow(file.path(project_root, annot_cfg$file), delim = "\t")
	annot_table$sample_name <- annot_table[[annot_cfg$sample_name_col]]

	if (!is.null(annot_cfg$sample_type)) {
		annot_table <- annot_table[annot_table$sample_type == annot_cfg$sample_type, ]
	}

	ffpe_tumoral <- annot_table[annot_table$preservation == annot_cfg$ffpe_preservation, ]
	frozen_tumoral <- annot_table[annot_table$preservation == annot_cfg$frozen_preservation, ]

	evaluate_sample_set(
		ffpe_tumoral = ffpe_tumoral,
		model_name = model_name,
		dataset = dataset,
		ffpe_snvf_dir = file.path(project_root, "ffpe-snvf", dataset, ffpe_snvf_variant_set),
		ground_truth_dir = file.path(project_root, "ground-truth", dataset, ground_truth_variant_set),
		ffpe_snvf_variant_set = ffpe_snvf_variant_set,
		snvf_ext = snvf_ext
	)

	invisible(NULL)
}

#!/usr/bin/env Rscript
library(io)
library(precrec)
library(dplyr)
source("../common-ffpe-snvf/R/eval.R")

#######################################################

#' Evaluate FFPE Filter's Performance
#'
#' Evaluates the performance of an artifact filter on FFPE tumor samples by comparing
#' model's predictions against ground truth variants from matched frozen tumor samples.
#'
#' @param ffpe_tumoral Data frame of FFPE tumor samples with columns: case_id, sample_name
#' @param frozen_tumoral Data frame of frozen tumor samples with columns: case_id, vcf_fid
#' @param model_name Character string specifying the model/filter name
#' @param ff_vcf_dir Character string specifying the directory containing frozen tumor VCF files
#' @param ffpe_snvf_dir Character string specifying the directory containing FFPE filtering model's results
#' @param case_id_col Column name for case IDs (default: "case_id")
#' @param sample_id_col Column name for sample IDs (default: "sample_name")
#' @param snvf_ext File extension for score files (default: "tsv")
#'
#' @return Invisibly returns NULL. Writes per-sample and overall evaluation results to disk.
#'
#' @details
#' For each sample, the function:
#' 1. Retrieves FFPE and matched frozen tumor metadata
#' 2. Reads model predictions and ground truth variants
#' 3. Preprocesses the data using model-specific logic
#' 4. Evaluates model performance if both true and false labels exist
#' 5. Writes results to disk
#'
#' Samples are skipped if no overlap or complete overlap exists between FFPE and frozen variants.
evaluate_sample_set <- function(
	ffpe_tumoral,
	frozen_tumoral,
	model_name,
	ffpe_snvf_dir,
	ground_truth_vset = NULL,
	ground_truth_dir = "../ground-truth",
	case_id_col = "case_id",
	sample_id_col = "sample_name",
	snvf_ext = "tsv"
) {

	dataset <- basename(dirname(ffpe_snvf_dir))
	variant_set <- basename(ffpe_snvf_dir)
	message(sprintf("Evaluating %s on Dataset: %s | Variant Set: %s:", toupper(model_name), dataset, variant_set))
	outdir_root <- file.path(dataset, variant_set)

	if (is.null(ground_truth_vset)){
		ground_truth_vset <- gsub("-micr1234", "", variant_set)
	} else {
		outdir_root <- file.path(dataset, paste0(variant_set, ".vs.ff_", ground_truth_vset))
	}
	print(ground_truth_vset)

	for (i in seq_len(nrow(ffpe_tumoral))){

		## Get FFPE sample metadata
		case_id <- ffpe_tumoral[i, case_id_col]
		sample_name <- ffpe_tumoral[i, sample_id_col]

		message(sprintf("	%d. Processing Sample: %s", i, sample_name))

		snvf_path <- file.path(ffpe_snvf_dir, model_name, sample_name, sprintf("%s.%s.%s", sample_name, model_name, snvf_ext))
		if (!file.exists(snvf_path)){
			message(sprintf("		Warning: %s SNVF does not exist at %s . Skipping", model_name, snvf_path))
			next
		}

		## Read prepared ground truth
		message("Using Ground Truths from FF Variant Set: ", ground_truth_vset)
		ground_truth_path <- file.path(ground_truth_dir, dataset, ground_truth_vset, sample_name, sprintf("%s.ground-truth.tsv", sample_name))
		ground_truth <- read.delim(ground_truth_path)
		ground_truth$truth <- as.logical(ground_truth$truth)

		# Read model's score for current sample and Apply model specific processing
		d <- preprocess_filter(read.delim(snvf_path), model_name)
		d <- merge(ground_truth, d, by=c("chrom", "pos", "ref", "alt"))

		## Ensure that the ground truth annotation are not all true or all false
		## These if so they cannot be evaluated
		## Write the scores with truth labels to disk for overall evaluation and skip evaluation
		if((nrow(d[d$truth, ]) == 0)){
			message(sprintf("		No true labels exist for %s. Skipping individual evaluation...", snvf_path))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}
		if((nrow(d[!d$truth, ]) == 0)){
			message(sprintf("		No false labels exist for %s. Skipping individual evaluation...", snvf_path))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}

		# Evaluate the filter's performance
		res <- evaluate_filter(d, model_name, sample_name)

		# Write results
		write_sample_eval(d, res, outdir_root, sample_name, model_name)
		
	}

	# Overall Evaluation
	## The scores annotated with ground truth is combined into a single dataframe
	message("	Performing overall evaluation across all samples")

	all_score_truth <- bind_rows(
		lapply(ffpe_tumoral[[sample_id_col]], function(sample_name) {
			path <- file.path(outdir_root, "model-scores_truths", sample_name, sprintf("%s_%s-scores_truths.parquet", sample_name, model_name))
			d <- read_scores_truth(path)
			if (is.null(d)){
				message(sprintf("		Warning: %s was not was not found. SKIPPING", path))
			} else {
				d$alt <- as.character(d$alt)
				d$sample_name <- sample_name
				return(d)
			}
		})
	)

	# Evaluate across all samples
	overall_res <- evaluate_filter(all_score_truth, model_name, "all-samples")
	write_overall_eval(all_score_truth, overall_res, outdir_root, "all-samples", model_name)
	message(cat("\tComplete.\n"))

}


########################################################

depth_table <- read_delim_arrow("../mosdepth/SRP044740/results/depth_summary.tsv", delim = "\t")
depth_table <- subset(depth_table, target == "target_frozen_d15_n13_noblack" & group == "FFPE" & pct_ge_15 > 50)
good_samples <- depth_table$run


models <- c("mobsnvf", "vafsnvf", "sobdetector", "gatk-obmm", "ideafix", "ffpolish", "ffperase") # 

for (model_name in models){

    if (model_name %in% c("mobsnvf", "vafsnvf", "sobdetector")){
        snvf_ext = "snv"
    } else {
        snvf_ext = "tsv"
    }

    # --- SRP044740 ---
    # Read Annotation Table
    lookup_table <- read.delim("../annot/SRP044740/sample-info_stage2.tsv")

    # Stratify annotation table based on FFPE and FF Somatic Variants
    ffpe_tumoral <- lookup_table[(lookup_table$preservation == "FFPE"), ]
    frozen_tumoral <- lookup_table[(lookup_table$preservation == "Frozen"), ]

    evaluate_sample_set(
        ffpe_tumoral = ffpe_tumoral,
        frozen_tumoral = frozen_tumoral,
        model_name = model_name,
        ffpe_snvf_dir = "../ffpe-snvf/SRP044740/filtered_pass-alignment-exome-blacklist-macni",
        snvf_ext = snvf_ext,
		ground_truth_vset = NULL
    )


    evaluate_sample_set(
        ffpe_tumoral = ffpe_tumoral,
        frozen_tumoral = frozen_tumoral,
        model_name = model_name,
        ffpe_snvf_dir = "../ffpe-snvf/SRP044740/filtered_pass-alignment-exome-blacklist-macni-micr1234",
        snvf_ext = snvf_ext,
		ground_truth_vset = NULL
    )

}

#!/usr/bin/env python
import polars as pl
import glob
import os
import logging
import sys

repo_root = ".."

## Local Dependencies
sys.path.append(f"{repo_root}/common-ffpe-snvf/python")
from common import read_variants, snv_filter


## Set up logging configuration
logging.basicConfig(
	stream=sys.stdout, 
	level=logging.INFO, 
	format='%(message)s', # %(asctime)s %(levelname)s:
	force=True
)

## Maps dataset accession to dataset names
dataset_dict = {
    "PRJEB8754" : "ENA_Betge15",
    "SRP044740" : "ENA_SRP044740",
    "PRJEB44073" : "ENA_Chong21",
    "SRP065941" : "ENA_Oh15"
}

def process_dataset(dataset: str, variant_set: str, annot_path: str, vcf_suffix: str = ".vcf.gz") -> None:
	"""
	Process a dataset to generate ground-truth variant tables for FFPE samples.

	For each FFPE sample, compares variants to matched frozen samples from the same case,
	marks variants present in any frozen sample as 'truth', and writes the result to disk.

	Args:
		dataset: Dataset identifier.
		variant_set: Variant set identifier.
		annot_path: Path to the sample annotation table for the specified dataset (TSV).
		vcf_suffix: Suffix for VCF files (default: '.vcf').
	"""
	logging.info(f"Processing dataset: {dataset}, variant set: {variant_set}")
	
	# Read the sample annotation table
	annot = pl.read_csv(annot_path, separator="\t")
	# Get a list of only the FFPE Samples
	ffpe_samples = annot.filter(pl.col("preservation") == "FFPE").get_column("sample_name").to_list()
	# Find all VCF file paths
	vcf_paths = sorted(glob.glob(f"{repo_root}/vcf/{dataset}/{variant_set}/*/*{vcf_suffix}"))
	# Filter the paths only keeping the FFPE samples
	ffpe_paths = [
		path for path in vcf_paths
		if any(sample in path for sample in ffpe_samples)
	]
	
	logging.info(f"Found {len(ffpe_paths)} FFPE VCF files")


	for i, path in enumerate(ffpe_paths, start=1):
		# Extract FFPE sample name and case ID
		ffpe_sample_name = path.split("/")[-2]
		sample_annot = annot.filter(pl.col("sample_name") == ffpe_sample_name)
		case_id = sample_annot[0, "case_id"]
		# preservation = sample_annot[0, "preservation"]

		logging.info(f"{i}. Processing FFPE sample: {ffpe_sample_name}")

		# Read and filter FFPE variants
		ffpe = (
			read_variants(path)
			.pipe(snv_filter)
			# .with_columns(
			# 	pl.lit(dataset_dict.get(dataset, dataset)).alias("dataset"),
			# 	pl.lit(ffpe_sample_name).alias("sample_name")
			# )
			.select(["chrom", "pos", "ref", "alt"]) #"dataset", "sample_name", 
		)

		# Get matching frozen sample names for the same case
		ff_sample_names = annot.filter(pl.col("preservation") == "Frozen", pl.col("case_id") == case_id).get_column("sample_name")
		logging.info(f"\t{len(ff_sample_names)} matched fresh frozen samples found")

		for j, ff_sample in enumerate(ff_sample_names, start=1):
			# Read frozen sample, filter variants
			logging.info(f"\t\tComparing with frozen sample {j}: {ff_sample}")
			ff_sample_path = f"{repo_root}/vcf/{dataset}/{variant_set}/{ff_sample}/{ff_sample}{vcf_suffix}"
			ff_col_name = f"in_ff_{j}"

			ff = (
				read_variants(ff_sample_path)
				.pipe(snv_filter)
				.with_columns(
					pl.col("pos").cast(pl.Int64),
					pl.lit(True).alias(ff_col_name)
				)
			)

			# Join FFPE and frozen sample on variant coordinates
			ffpe = (
				ffpe
				.join(ff, how="left", on=["chrom", "pos", "ref", "alt"])
				.with_columns(pl.col(ff_col_name).fill_null(False))
			)

		# Mark variants present in any frozen sample as "truth"
		ff_cols = [col for col in ffpe.columns if "in_ff_" in col]
		ffpe = ffpe.with_columns(pl.any_horizontal(ff_cols).alias("truth"))

		# Write ground-truth table to output directory
		outdir = f"{repo_root}/ground-truth/{dataset}/{variant_set}/{ffpe_sample_name}"
		os.makedirs(outdir, exist_ok=True)
		outpath = f"{outdir}/{ffpe_sample_name}.ground-truth.tsv"
		ffpe.write_csv(outpath, separator="\t")
		logging.info(f"\tGround-truth written to: {outpath}")

	logging.info("Complete.\n")
		

## ENA Betge15
# process_dataset(
#     dataset="PRJEB8754",
#     variant_set="dup-unmarked_raw_filtermutectcalls_obmm_unfiltered",
#     annot_path = f"../annot/PRJEB8754/sample-info_matched-ff-ffpe_on-pat-id-sample-type.tsv"
# )

# process_dataset(
#     dataset="PRJEB8754",
#     variant_set="dup-unmarked_filtered_pass-orient-pos-sb",
#     annot_path = f"../annot/PRJEB8754/sample-info_matched-ff-ffpe_on-pat-id-sample-type.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset="PRJEB8754",
#     variant_set="dup-unmarked_filtered_pass-orient-pos-sb-vaf-dp",
#     annot_path = f"../annot/PRJEB8754/sample-info_matched-ff-ffpe_on-pat-id-sample-type.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset="PRJEB8754",
#     variant_set="dup-unmarked_filtered_pass-orient-pos-sb-vaf-dp-macni",
#     annot_path = f"../annot/PRJEB8754/sample-info_matched-ff-ffpe_on-pat-id-sample-type.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset="PRJEB8754",
#     variant_set="dup-unmarked_filtered_pass-orient-pos-sb-vaf-dp-blacklist",
#     annot_path = f"../annot/PRJEB8754/sample-info_matched-ff-ffpe_on-pat-id-sample-type.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# ## ENA Chong21
# process_dataset(
#     dataset = "PRJEB44073",
#     variant_set = "filtered_pass-orientation",
#     annot_path = f"{repo_root}/annot/PRJEB44073/sample-info_stage3.tsv"
# )

# process_dataset(
#     dataset = "PRJEB44073",
#     variant_set = "filtered_pass-orientation-exome",
#     annot_path = f"{repo_root}/annot/PRJEB44073/sample-info_stage3.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset = "PRJEB44073",
#     variant_set = "filtered_pass-orientation-exome-blacklist",
#     annot_path = f"{repo_root}/annot/PRJEB44073/sample-info_stage3.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset = "PRJEB44073",
#     variant_set = "filtered_pass-orientation-exome-blacklist-macni",
#     annot_path = f"{repo_root}/annot/PRJEB44073/sample-info_stage3.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset = "PRJEB44073",
#     variant_set = "filtered_pass-orientation-dp20-blacklist-macni",
#     annot_path = f"{repo_root}/annot/PRJEB44073/sample-info_stage3.tsv"
# )


## ENA SRP044740
# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-exome",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-blacklist",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-blacklist-macni",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-exome-blacklist",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-exome-blacklist-macni",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-dp15pileup",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-dp15pileup-blacklist",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-orientation-dp15pileup-blacklist-macni",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

# process_dataset(
#     dataset = "SRP044740",
#     variant_set = "filtered_pass-alignment-exome-blacklist",
#     annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
# )

process_dataset(
    dataset = "SRP044740",
    variant_set = "filtered_pass-alignment-exome-blacklist-macni",
    annot_path = f"{repo_root}/annot/SRP044740/sample-info_stage2.tsv"
)

# ## ENA Oh15
# process_dataset(
#     dataset = "SRP065941",
#     variant_set = "filtered_pass-orientation",
#     annot_path = f"{repo_root}/annot/SRP065941/sample_annotation_stage2_tumor-only.tsv"
# )

# process_dataset(
#     dataset = "SRP065941",
#     variant_set = "filtered_pass-orientation-dp20",
#     annot_path = f"{repo_root}/annot/SRP065941/sample_annotation_stage2_tumor-only.tsv"
# )

# process_dataset(
#     dataset = "SRP065941",
#     variant_set = "filtered_pass-orientation-blacklist",
#     annot_path = f"{repo_root}/annot/SRP065941/sample_annotation_stage2_tumor-only.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset = "SRP065941",
#     variant_set = "filtered_pass-orientation-exome",
#     annot_path = f"{repo_root}/annot/SRP065941/sample_annotation_stage2_tumor-only.tsv",
# 	vcf_suffix=".vcf.gz"
# )

# process_dataset(
#     dataset = "SRP065941",
#     variant_set = "filtered_pass-orientation-exome-blacklist",
#     annot_path = f"{repo_root}/annot/SRP065941/sample_annotation_stage2_tumor-only.tsv",
# 	vcf_suffix=".vcf.gz"
# )


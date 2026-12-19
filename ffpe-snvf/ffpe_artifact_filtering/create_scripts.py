import os
import glob
import polars as pl
import sys

repo_root = f"../.."
# Local dependencies
sys.path.append(f"{repo_root}/common-ffpe-snvf/python")
from common import return_path_if_exists

## Functions
def create_filtering_scripts(models: list, vcf_path: str, bam_path: str, filtered_outdir: str, sample_name: str, ref_path: str, script_outdir_root: str = ".") -> None:
	for model in models:

		outdir = f"{script_outdir_root}/script_{model}"
		os.makedirs(outdir, exist_ok=True)
	
		if model == "ideafix":	
			template_dir = return_path_if_exists(f"{repo_root}/common-ffpe-snvf/R/{model}.R", abs=True)
			content = f"#!/usr/bin/env Rscript\nRscript {template_dir} --vcf '{vcf_path}' --ref '{ref_path}' --outdir '{filtered_outdir}/{model}/{sample_name}'\n"


		elif model == "ffpolish":
			content = f"#!/usr/bin/env bash \nffpolish filter -o {filtered_outdir}/ffpolish/{sample_name} -p {sample_name} {ref_path} {vcf_path} {bam_path} \n"
			
		elif model == "fifa":
			template_dir = return_path_if_exists(f"{repo_root}/common-ffpe-snvf/templates/ffpe-snvf/{model}.sh.template", abs=True)
			content = f"#!/bin/bash\nFIFA_OUTPUT_FORMAT=tsv bash {template_dir} '{bam_path}' '{vcf_path}' '{filtered_outdir}/{model}/{sample_name}' '{ref_path}' '{sample_name}'\n"

		elif model == "gatk-fbob":
			template_dir = return_path_if_exists(f"{repo_root}/common-ffpe-snvf/templates/ffpe-snvf/gatk-fbob.sh.template", abs=True)
			artifact_dir = os.path.join(os.path.dirname(filtered_outdir), "gatk-fbob_artifacts")
			content = f"#!/bin/bash\nGATK_FBOB_ARTIFACT_DIR='{artifact_dir}' bash {template_dir} '{bam_path}' '{vcf_path}' '{filtered_outdir}/{model}/{sample_name}' '{ref_path}'\n"

		else:
			template_dir = return_path_if_exists(f"{repo_root}/common-ffpe-snvf/templates/ffpe-snvf/{model}.sh.template", abs=True)
			content = f"#!/bin/bash\nbash {template_dir} '{bam_path}' '{vcf_path}' '{filtered_outdir}/{model}/{sample_name}' '{ref_path}'\n"

		filename = f"{outdir}/{model}_{sample_name}.sh"
		with open(filename, "w") as f:
			f.write(content)
			
		print(f"Created {model} filtering script for {vcf_path}")

#--------------------

## user parameters
models = ["mobsnvf", "vafsnvf", "sobdetector", "ideafix", "ffpolish", "fifa", "gatk-fbob"]
if os.environ.get("SNVF_MODELS"):
	models = [m.strip() for m in os.environ["SNVF_MODELS"].split(",") if m.strip()]
ref_path = return_path_if_exists(f"{repo_root}/data/ref/Homo_sapiens_assembly38.fasta", abs=True)

# Clean SRP044740 chain starting from the August post-fastp exome-blacklist set.
if os.environ.get("SNVF_CLEAN_SRP044740") == "1":
	vcf_paths = sorted([
		os.path.abspath(path)
		for path in glob.glob(f"{repo_root}/vcf/SRP044740/filtered_pass-orientation-exome-blacklist/*/*FFPE*.vcf.gz")
	])
	filtered_outdir = os.path.abspath(
		f"{repo_root}/ffpe-snvf/SRP044740/filtered_pass-orientation-exome-blacklist"
	)
	bam_dir = f"{repo_root}/data/SRP044740/bam"

	for vcf_path in vcf_paths:
		sample_name = os.path.basename(vcf_path).removesuffix(".gz").removesuffix(".vcf")
		bam_path = return_path_if_exists(f"{bam_dir}/{sample_name}/{sample_name}.bam", abs=True)
		create_filtering_scripts(
			models, vcf_path, bam_path, filtered_outdir, sample_name, ref_path,
			script_outdir_root="srp044740_clean"
		)

	print("Clean SRP044740 scripts created.")
	sys.exit(0)

# Process each dataset
# PRJEB8754 is intentionally not processed here.

## PRJEB44073
vcf_paths = sorted([os.path.abspath(path) for path in glob.glob(f"{repo_root}/vcf/PRJEB44073/filtered_pass-orientation/*/*.vcf.gz")])
filtered_outdir = os.path.abspath(f"{repo_root}/ffpe-snvf/PRJEB44073/filtered_pass-orientation")
bam_dir = f"{repo_root}/data/PRJEB44073/bam"

annot = pl.read_csv(f"{repo_root}/annot/PRJEB44073/sample-info_stage3.tsv", separator = "\t")
ffpe_samples = annot.filter(pl.col("preservation") == "FFPE").get_column("sample_name").to_list()

# skip non FFPE vcfs
vcf_paths = [path for path in vcf_paths if any(sample in path for sample in ffpe_samples)]

for vcf_path in vcf_paths:
	
	sample_name = os.path.basename(vcf_path).removesuffix(".gz").removesuffix(".vcf")
	
	bam_path = return_path_if_exists(f"{bam_dir}/{sample_name}/{sample_name}.bam", abs=True)
	create_filtering_scripts(models, vcf_path, bam_path, filtered_outdir, sample_name, ref_path)
	
print("All filtering scripts created.")


## SRP044740
vcf_paths = sorted([os.path.abspath(path) for path in glob.glob(f"{repo_root}/vcf/SRP044740/filtered_pass-orientation_old/*/*FFPE*.vcf.gz")])
filtered_outdir = os.path.abspath(f"{repo_root}/ffpe-snvf/SRP044740/filtered_pass-orientation")
bam_dir = f"{repo_root}/data/SRP044740/bam"

# skip non FFPE vcfs
for vcf_path in vcf_paths:

	sample_name = os.path.basename(vcf_path).removesuffix(".gz").removesuffix(".vcf")
	
	bam_path = return_path_if_exists(f"{bam_dir}/{sample_name}/{sample_name}.bam", abs=True)
	create_filtering_scripts(models, vcf_path, bam_path, filtered_outdir, sample_name, ref_path)


## SRP065941
vcf_paths = sorted([os.path.abspath(path) for path in glob.glob(f"{repo_root}/vcf/SRP065941/filtered_pass-orientation/*/*.vcf.gz")])
filtered_outdir = os.path.abspath(f"{repo_root}/ffpe-snvf/SRP065941/filtered_pass-orientation")
bam_dir = f"{repo_root}/data/SRP065941/bam"

# skip non FFPE vcfs
for vcf_path in vcf_paths:
	if "frozen" in vcf_path.lower():
		continue
	
	sample_name = os.path.basename(vcf_path).removesuffix(".gz").removesuffix(".vcf")
	
	bam_path = return_path_if_exists(f"{bam_dir}/{sample_name}/{sample_name}.bam", abs=True)
	create_filtering_scripts(models, vcf_path, bam_path, filtered_outdir, sample_name, ref_path)

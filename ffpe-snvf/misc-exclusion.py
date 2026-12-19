#!/usr/bin/env python
import polars as pl
from pathlib import Path
from tqdm import tqdm
import sys
from typing import Optional

# Local Dependencies
repo_root = Path("..")
sys.path.append(str(repo_root / "common-ffpe-snvf" / "python"))
from common import read_variants

def get_filtering_summary(
    sample_name: str, 
    model: str, 
    orig_var_set: str, 
    new_var_set: str, 
    snvf: pl.DataFrame, 
    target_vars: pl.DataFrame, 
    filtered_snvf: pl.DataFrame
) -> dict:

    n_orig = snvf.height
    n_target = target_vars.height
    n_filtered = filtered_snvf.height

    summary = {
        "original_var_set" : orig_var_set,
        "new_var_set" : new_var_set,
        "sample_name" : sample_name,
        "model" : model,
        "n_var_original" : n_orig,
        "n_var_target_set" : n_target,
        "n_var_filtered_snvf": n_filtered,
        "n_var_removed" : n_orig - n_filtered,
        "pct_removed" : ((n_orig - n_filtered) / n_orig) * 100
    }

    return summary

def get_ffpe_snvf_paths(dataset: str, variant_set: str) -> list[Path]:
	"""
	Returns the path for each FFPE SNVF model's
	results for a specified variant set and dataset
	"""

	base_dir = repo_root / "ffpe-snvf" / dataset / variant_set

	patterns = [
		"*/*/*.mobsnvf.snv",
		"*/*/*.vafsnvf.snv",
		"*/*/*.sobdetector.snv",
		"*/*/*.ideafix.tsv",
		"*/*/*.gatk-obmm.tsv",
		"*/*/*.ffpolish.tsv",
		"*/*/*.ffperase.tsv",
	]

	paths = []
	for pattern in patterns:
		paths.extend(base_dir.glob(pattern))

	return sorted(paths)


## SNVF Blacklist Filtering
## Wrapper Function
def filter_dataset(dataset: str, source_variant_set: str, target_variant_set: str, vcf_ext: str = "vcf.gz") -> None:


	print(f"Processing Dataset: {dataset} | Source Variant Set: {source_variant_set} | Target Variant Set: {target_variant_set}")

	vcf_dir = repo_root / "vcf" / dataset / target_variant_set

	ffpe_snvf = get_ffpe_snvf_paths(dataset, source_variant_set)

	filtering_summary = []

	for path in tqdm(ffpe_snvf):
		model = path.parts[-3]
		sample_name = path.parts[-2]
		fname = path.name


		snvf = pl.read_csv(path, separator="\t", infer_schema_length=1000)

		target_vars_path = vcf_dir / sample_name / f"{sample_name}.{vcf_ext}"
		target_vars = read_variants(target_vars_path)

		if model == "ffperase":
			filtered_snvf = snvf.join(target_vars, left_on= ["CHR", "START", "REF", "ALT"], right_on= ["chrom", "pos", "ref", "alt"], how="semi")
		else:
			filtered_snvf = snvf.join(target_vars, on = ["chrom", "pos", "ref", "alt"], how="semi")

		filtered_snvf_outdir = Path(dataset) / target_variant_set / model / sample_name
		filtered_snvf_outdir.mkdir(parents=True, exist_ok=True)


		sample_filtering_summary = get_filtering_summary(
			sample_name,
			model,
			source_variant_set,
			target_variant_set,
			snvf,
			target_vars,
			filtered_snvf
		)

		filtering_summary.append(sample_filtering_summary)
		filtered_snvf.write_csv(filtered_snvf_outdir / fname, separator="\t")

	summary_outpath = Path(dataset) / target_variant_set / "blacklist-exclusion_filtering-summary.tsv"
	pl.DataFrame(filtering_summary).write_csv(summary_outpath, separator="\t")

### Filter specified variant set from each dataset

filter_dataset(dataset="SRP044740", source_variant_set="filtered_pass-orientation", target_variant_set="filtered_pass-alignment-exome-blacklist")

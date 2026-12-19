#!/usr/bin/env python3

# Prepare json input files for WDL mutect2 workflow

import json
import textwrap
from pathlib import Path

# ---
project_root = Path("../../..").resolve()

def existance_check(path: Path) -> Path:
    if path.exists():
        return path
    else:
        raise FileNotFoundError(str(path))

# adjust this to wherever the wdl actually lives relative to project_root
wdl_path = project_root / "wdl/bam_variant_mutect2.wdl"

# absolute path is required in the json input files for WDL
ref_root = project_root / "data/ref"
ref_fname = "Homo_sapiens_assembly38"
vcf_root = project_root / "data/gatk-best-practices/somatic-hg38"
bam_root = project_root / "data/SRP044740/bam"
bundle_root = project_root / "data/gatk-test-data/mutect2"
gatk_path = existance_check(Path(
	"/home/moyukh/miniconda3/envs/bio/share/gatk4-4.6.2.0-0/gatk-package-4.6.2.0-local.jar"
))

inputs_dir = Path("inputs").resolve()
inputs_dir.mkdir(exist_ok=True, parents=True)

script_dir = Path("job").resolve()
script_dir.mkdir(exist_ok=True, parents=True)

ref_stem = str(ref_root / ref_fname)
ref_fasta = existance_check(Path(ref_stem + ".fasta"))
ref_fai = existance_check(Path(ref_stem + ".fasta.fai"))
ref_dict = existance_check(Path(ref_stem + ".dict"))

intervals = existance_check(project_root / "mosdepth/SRP044740/results/target_frozen_d15_n13_noblack.bed")

pon = existance_check(vcf_root / "1000g_pon.hg38.vcf.gz")
pon_idx = existance_check(vcf_root / "1000g_pon.hg38.vcf.gz.tbi")
gnomad = existance_check(vcf_root / "af-only-gnomad.hg38.vcf.gz")
gnomad_idx = existance_check(vcf_root / "af-only-gnomad.hg38.vcf.gz.tbi")
variants_for_contamination = existance_check(vcf_root / "small_exac_common_3.hg38.vcf.gz")
variants_for_contamination_idx = existance_check(vcf_root / "small_exac_common_3.hg38.vcf.gz.tbi")

realignment_index_bundle = existance_check(bundle_root / "Homo_sapiens_assembly38.index_bundle")

# base wdl input
base = {
	'bam_variant_mutect2.run_funcotator': False,
	'bam_variant_mutect2.intervals': str(intervals),
	'bam_variant_mutect2.ref_fasta': str(ref_fasta),
	'bam_variant_mutect2.ref_fai': str(ref_fai),
	'bam_variant_mutect2.ref_dict': str(ref_dict),
	'bam_variant_mutect2.pon': str(pon),
	'bam_variant_mutect2.pon_idx': str(pon_idx),
	'bam_variant_mutect2.gnomad': str(gnomad),
	'bam_variant_mutect2.gnomad_idx': str(gnomad_idx),
	'bam_variant_mutect2.variants_for_contamination': str(variants_for_contamination),
	'bam_variant_mutect2.variants_for_contamination_idx': str(variants_for_contamination_idx),
	'bam_variant_mutect2.realignment_index_bundle': str(realignment_index_bundle),
	'bam_variant_mutect2.realignment_extra_args': '--dont-skip-filtered-variants',
	'bam_variant_mutect2.scatter_count': 1,
	'bam_variant_mutect2.gatk_docker': 'broadinstitute/gatk:4.6.2.0',
	'bam_variant_mutect2.gatk_override': str(gatk_path),
	'bam_variant_mutect2.mutect2_scatter_mem_gb': 4,
	'bam_variant_mutect2.run_orientation_bias_mixture_model_filter': True,
}

# ----

bams = sorted(bam_root.glob("*/*.bam"))

for i, bam in enumerate(bams, start=1):

	sample_name = bam.parent.name

	bam = existance_check(bam)
	bai = existance_check(bam.with_suffix(bam.suffix + ".bai"))

	# write wdl input json file for each sample
	out = base.copy()
	out['bam_variant_mutect2.tumor_bam'] = str(bam)
	out['bam_variant_mutect2.tumor_bai'] = str(bai)
	inputs_path = inputs_dir / f"{sample_name}.inputs"
	with inputs_path.open('w') as inpf:
		inpf.write(json.dumps(out, indent=True, sort_keys=True))

	exec_path = script_dir / f"{sample_name}.sh"
	execf_content = fr"""
		#!/usr/bin/env bash

		set -euo pipefail

		cromwell run {wdl_path} -i {inputs_path}
		"""
	execf_content = textwrap.dedent(execf_content).lstrip("\n")
	exec_path.write_text(execf_content)

	print(f"{i}. Prepared inputs for: {sample_name}")

print("Done.")


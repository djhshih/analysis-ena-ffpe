#!/usr/bin/env python
from pathlib import Path
import subprocess

variant_dir = Path("cromwell-executions/bam_variant_mutect2")
variant_paths = sorted(variant_dir.glob("*/call-vcf_filter/execution/*-filtered.vcf"))

raw_outdir_root = Path("../raw_filtermutectcalls-obmm=exome-blacklist")
filtered_outdir_root = Path("../filtered_pass-orientation-exome-blacklist")


def compress_and_index(src_path: Path, out_path: Path, extra_view_args=None):
    if out_path.exists():
        print(f"\t\t'{out_path.name}' already exists at '{out_path.parent}'\n\t\tSKIPPING...")
        return

    view_args = ["bcftools", "view"]
    if extra_view_args:
        view_args += extra_view_args
    view_args += ["-Oz", "-o", str(out_path), str(src_path)]

    subprocess.run(view_args, check=True)
    print(f"\t\tCreated: {out_path.name}")

    subprocess.run(["bcftools", "index", "-t", str(out_path)], check=True)
    print(f"\t\tIndexed: {out_path.name}.tbi")


for i, path in enumerate(variant_paths, start=1):
    sample_id = path.name.removesuffix("-filtered.vcf")
    out_filename = f"{sample_id}.vcf.gz"

    print(f"{i}. Collecting results for: '{sample_id}'")
    # Raw (unfiltered) compressed + indexed
    raw_outdir = raw_outdir_root / sample_id
    raw_outdir.mkdir(parents=True, exist_ok=True)
    print(f"\t i. Raw VCFs, at: '{raw_outdir}'")
    compress_and_index(path, raw_outdir / out_filename)

    # PASS/orientation-filtered, compressed + indexed
    filtered_outdir = filtered_outdir_root / sample_id
    filtered_outdir.mkdir(parents=True, exist_ok=True)
    print(f"\t ii. Pass + Orientation annotated variants, at: '{filtered_outdir}'")
    compress_and_index(
        path,
        filtered_outdir / out_filename,
        extra_view_args=["-i", 'FILTER="PASS" || FILTER="orientation"'],
    )

print("\nDone.")

#!/usr/bin/env python
from pathlib import Path
import subprocess

variant_dir = Path("cromwell-executions/bam_variant_mutect2")
variant_paths = sorted(variant_dir.glob("*/call-bam_alignment_artifacts_filter/execution/*-filtered.vcf"))

filtered_outdir_root = Path("../filtered_pass-alignment-exome-blacklist")


def compress_and_index(src_path: Path, out_path: Path, extra_view_args=None):
    if out_path.exists():
        print(f"'{out_path.name}' already exists at '{out_path.parent}'\n\tSKIPPING...")
        return

    view_args = ["bcftools", "view"]
    if extra_view_args:
        view_args += extra_view_args
    view_args += ["-Oz", "-o", str(out_path), str(src_path)]

    subprocess.run(view_args, check=True)
    print(f"\tCreated: {out_path.name}")

    subprocess.run(["bcftools", "index", "-t", str(out_path)], check=True)
    print(f"\tIndexed: {out_path.name}.tbi")


for i, path in enumerate(variant_paths, start = 1):
    sample_id = path.name.removesuffix("-filtered.vcf")
    out_filename = f"{sample_id}.vcf.gz"


    # PASS/orientation+alignemnt filtered, compressed + indexed
    filtered_outdir = filtered_outdir_root / sample_id
    filtered_outdir.mkdir(parents=True, exist_ok=True)
    print(f"{i}. Collecting results for '{sample_id}' at '{filtered_outdir}'")
    compress_and_index(
        path,
        filtered_outdir / out_filename,
        extra_view_args=["-i", 'FILTER="PASS" || FILTER="orientation"'],
    )

print("\nDone.")

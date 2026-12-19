#!/usr/bin/env python
"""Build the ENA cisCall variant-set chains from the exome-target outputs.

cisCall is run once on the exome target set for SRP065941. This script builds:
  SRP065941: exome -> exome-blacklist -> exome-blacklist-micr1234

Steps are semi-joins to the corresponding VCF set; the MicroSEC step is an
anti-join to the MicroSEC artifact table. SRP065941 is the active cisCall
dataset once all five FFPE base outputs are present.
"""

import sys
from pathlib import Path

import polars as pl

repo_root = Path("..").resolve()
sys.path.append(str(repo_root / "common-ffpe-snvf" / "python"))
from common import read_variants

MODEL = "ciscall"
ACTIVE_DATASETS = ["SRP065941"]

CHAINS = {
	"SRP065941": [
		dict(out_set="filtered_pass-orientation-exome-blacklist",
		     vcf_set="filtered_pass-orientation-exome-blacklist"),
		dict(out_set="filtered_pass-orientation-exome-blacklist-micr1234",
		     vcf_set="filtered_pass-orientation-exome-blacklist",
		     microsec_set="filtered_pass-orientation"),
	],
}


def load_microsec_artifacts(dataset: str, microsec_set: str, sample: str) -> pl.DataFrame | None:
	path = repo_root / "microsec" / dataset / microsec_set / sample / f"{sample}.microsec.tsv"
	if not path.exists():
		return None
	microsec = pl.read_csv(path, separator="\t", infer_schema_length=100000, null_values="NA")
	if "Pos" in microsec.columns:
		microsec = microsec.with_columns(pl.col("Pos").cast(pl.Int64))
	return microsec.filter(pl.col("msec_filter_1234").is_not_null())


def main() -> None:
	for dataset in ACTIVE_DATASETS:
		steps = CHAINS[dataset]
		base_dir = repo_root / "ffpe-snvf" / dataset / "filtered_pass-orientation-exome" / MODEL
		base_paths = sorted(base_dir.glob("*/*.ciscall.tsv"))
		print(f"{dataset}: {len(base_paths)} cisCall base files")
		if not base_paths:
			continue

		current = {}
		for path in base_paths:
			df = pl.read_csv(path, separator="\t", infer_schema_length=1000)
			df.columns = [c.lower() for c in df.columns]
			current[path.parent.name] = (df, path.name)

		for step in steps:
			out_set = step["out_set"]
			vcf_dir = repo_root / "vcf" / dataset / step["vcf_set"]
			microsec_set = step.get("microsec_set")
			out_dir = repo_root / "ffpe-snvf" / dataset / out_set / MODEL

			for sample, (df, fname) in list(current.items()):
				vcf_path = vcf_dir / sample / f"{sample}.vcf.gz"
				if not vcf_path.exists():
					print(f"  WARNING: missing VCF for {dataset}/{sample}: {vcf_path}")
					continue

				target = read_variants(str(vcf_path)).select(["chrom", "pos", "ref", "alt"])
				filtered = df.join(target, on=["chrom", "pos", "ref", "alt"], how="semi")

				if microsec_set:
					artifacts = load_microsec_artifacts(dataset, microsec_set, sample)
					if artifacts is None:
						print(f"  WARNING: missing MicroSEC for {dataset}/{sample}")
						continue
					filtered = filtered.join(
						artifacts,
						left_on=["chrom", "pos", "ref", "alt"],
						right_on=["Chr", "Pos", "Ref", "Alt"],
						how="anti",
					)

				out_path = out_dir / sample / fname
				out_path.parent.mkdir(parents=True, exist_ok=True)
				filtered.write_csv(out_path, separator="\t")
				current[sample] = (filtered, fname)
				print(f"  {dataset}/{sample} -> {out_set}: {filtered.height} variants")


if __name__ == "__main__":
	main()

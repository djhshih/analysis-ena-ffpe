#!/usr/bin/env python
"""Filter ENA FIREVAT results into the per-cohort target sets.

FIREVAT is run on ``filtered_pass-orientation-exome-blacklist`` for all three
cohorts. This script builds:

  PRJEB44073 / SRP044740:
    - exome-blacklist            (source)
    - exome-blacklist-macni      (semi-join to the MACNI VCF)
    - exome-blacklist-macni-micr1234
                                 (anti-join MicroSEC artifacts to the MACNI set)

  SRP065941:
    - exome-blacklist            (source)
    - exome-blacklist-micr1234   (anti-join MicroSEC artifacts)
"""

import sys
from pathlib import Path

import polars as pl

repo_root = Path("..").resolve()
sys.path.append(str(repo_root / "common-ffpe-snvf" / "python"))
from common import read_variants

MODEL = "firevat"
SOURCE_SET = "filtered_pass-orientation-exome-blacklist"

CHAINS = {
	"PRJEB44073": dict(
		microsec_set="filtered_pass-orientation-exome",
		steps=[
			dict(out_set="filtered_pass-orientation-exome-blacklist-macni",
			     vcf_set="filtered_pass-orientation-exome-blacklist-macni"),
			dict(out_set="filtered_pass-orientation-exome-blacklist-macni-micr1234",
			     vcf_set="filtered_pass-orientation-exome-blacklist-macni",
			     microsec=True),
		],
	),
	"SRP044740": dict(
		microsec_set="filtered_pass-orientation-exome",
		steps=[
			dict(out_set="filtered_pass-orientation-exome-blacklist-macni",
			     vcf_set="filtered_pass-orientation-exome-blacklist-macni"),
			dict(out_set="filtered_pass-orientation-exome-blacklist-macni-micr1234",
			     vcf_set="filtered_pass-orientation-exome-blacklist-macni",
			     microsec=True),
		],
	),
	"SRP065941": dict(
		microsec_set="filtered_pass-orientation",
		steps=[
			dict(out_set="filtered_pass-orientation-exome-blacklist-micr1234",
			     vcf_set="filtered_pass-orientation-exome-blacklist",
			     microsec=True),
		],
	),
}


def read_microsec(path: Path) -> pl.DataFrame:
	msec = pl.read_csv(
		path, separator="\t", infer_schema_length=100000, null_values="NA"
	)
	if "Pos" in msec.columns:
		msec = msec.with_columns(pl.col("Pos").cast(pl.Int64))
	return msec.filter(pl.col("msec_filter_1234").is_not_null())


def main() -> None:
	for dataset, cfg in CHAINS.items():
		source_dir = repo_root / "ffpe-snvf" / dataset / SOURCE_SET / MODEL
		firevat_paths = sorted(source_dir.glob("*/*.firevat.tsv"))
		print(f"{dataset}: {len(firevat_paths)} FIREVAT base files")
		if not firevat_paths:
			continue

		for src in firevat_paths:
			sample = src.parent.name
			df = pl.read_csv(src, separator="\t", infer_schema_length=1000)
			df.columns = [c.lower() for c in df.columns]

			current = df
			current_set = SOURCE_SET

			for step in cfg["steps"]:
				vcf = (
					repo_root / "vcf" / dataset / step["vcf_set"]
					/ sample / f"{sample}.vcf.gz"
				)
				if not vcf.exists():
					print(f"  WARNING: missing VCF for {sample}: {vcf}")
					continue
				target = read_variants(str(vcf)).select(["chrom", "pos", "ref", "alt"])
				filtered = current.join(
					target, on=["chrom", "pos", "ref", "alt"], how="semi"
				)

				if step.get("microsec"):
					msec_path = (
						repo_root / "microsec" / dataset / cfg["microsec_set"]
						/ sample / f"{sample}.microsec.tsv"
					)
					if not msec_path.exists():
						print(f"  WARNING: missing MicroSEC for {sample}: {msec_path}")
						continue
					artifacts = read_microsec(msec_path)
					filtered = filtered.join(
						artifacts,
						left_on=["chrom", "pos", "ref", "alt"],
						right_on=["Chr", "Pos", "Ref", "Alt"],
						how="anti",
					)

				out = (
					repo_root / "ffpe-snvf" / dataset / step["out_set"]
					/ MODEL / sample / src.name
				)
				out.parent.mkdir(parents=True, exist_ok=True)
				filtered.write_csv(out, separator="\t")
				print(f"  {dataset}/{sample} -> {step['out_set']}: {filtered.height}")
				current = filtered
				current_set = step["out_set"]


if __name__ == "__main__":
	main()

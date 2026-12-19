#!/usr/bin/env bash

set -euo pipefail

usage() {
	echo "Usage: $0 <xgboost|rf> <dataset> <variant_set>" >&2
	echo "       $0 <xgboost|rf> <variant_set>" >&2
	echo "  Adjusts {sample}.ideafix.tsv symlinks under the matching ideafix output directory." >&2
	echo "  dataset examples: FFX, EGAD50000001950, PRJEB44073, SRP044740" >&2
	echo "  For vcf-tumor-only-ffpe-snvf (TCGA), use the two-argument form with <variant_set>." >&2
	exit 1
}

if [ "$#" -ne 2 ] && [ "$#" -ne 3 ]; then
	usage
fi

model="$1"
if [ "$#" -eq 2 ]; then
	dataset=""
	variant_set="$2"
else
	dataset="$2"
	variant_set="$3"
fi

case "$model" in
	xgboost|ideafix-xgboost)
		model_tag="ideafix-xgboost"
		;;
	rf|ideafix-rf)
		model_tag="ideafix-rf"
		;;
	*)
		echo "Error: first argument must be 'xgboost' or 'rf' (got: $model)" >&2
		exit 1
		;;
esac

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

candidates=()
if [ -n "$dataset" ]; then
	candidates+=("${script_dir}/${dataset}/${variant_set}/ideafix")
	candidates+=("${script_dir}/${variant_set}/ideafix")
	candidates+=("${script_dir}/../../${dataset}/${variant_set}/ideafix")
fi
candidates+=("${script_dir}/${variant_set}/ideafix")

ideafix_dir=""
for candidate in "${candidates[@]}"; do
	if [ -d "${candidate}" ]; then
		ideafix_dir="${candidate}"
		break
	fi
done

if [ -z "${ideafix_dir}" ]; then
	echo "Error: could not find ideafix output directory for model=${model}, dataset=${dataset:-<direct>}, variant_set=${variant_set}" >&2
	echo "Searched:" >&2
	for candidate in "${candidates[@]}"; do
		echo "  ${candidate}" >&2
	done
	exit 1
fi

updated=0
missing=0
for sample_dir in "${ideafix_dir}"/*/; do
	[ -d "${sample_dir}" ] || continue
	sample_dir="${sample_dir%/}"

	# Sample identifiers may be directory names (EGA/ENA/SEQC2) or filenames
	# inside a case directory (TCGA). Collect unique sample names from all
	# available model files so missing selected-model files are still detected.
	shopt -s nullglob
	model_files=(
		"${sample_dir}"/*.ideafix-xgboost.tsv
		"${sample_dir}"/*.ideafix-rf.tsv
	)
	shopt -u nullglob
	declare -A seen=()
	for model_file in "${model_files[@]}"; do
		model_base="$(basename "${model_file}")"
		sample="$(echo "${model_base}" | sed -E 's/\.ideafix-(xgboost|rf)\.tsv$//')"
		if [[ -n "${seen[${sample}]:-}" ]]; then
			continue
		fi
		seen["${sample}"]=1
		target="${sample_dir}/${sample}.${model_tag}.tsv"
		if [ ! -f "${target}" ]; then
			echo "[warn] missing target for ${sample}: ${target}" >&2
			missing=$((missing + 1))
			continue
		fi
		ln -sfn "$(basename "${target}")" "${sample_dir}/${sample}.ideafix.tsv"
		updated=$((updated + 1))
	done
	unset seen
done

echo "Updated ${updated} symlink(s) in ${ideafix_dir} to ${model_tag}.tsv"
if [ "${missing}" -ne 0 ]; then
	echo "Error: ${missing} sample(s) missing ${model_tag}.tsv" >&2
	exit 1
fi

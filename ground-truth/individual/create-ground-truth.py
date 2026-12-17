#!/usr/bin/env python3
"""Build matched fresh-frozen ground-truth tables for SEQC2.

For each FFPE sample, the master table is built once on the superset variant
set using the matched fresh-frozen data type (WES for FFX, WGS for FFG).
Interval-filtered branches only remove variants, so they reuse the master table
and evaluation restricts it to the variants present in each branch.
"""

from __future__ import annotations

import argparse
import glob
import logging
import sys
from pathlib import Path

import polars as pl

repo_root = Path(__file__).resolve().parents[2]

## Local Dependencies
sys.path.append(str(repo_root / "common-ffpe-snvf/python"))
from common import read_variants, snv_filter  # noqa: E402


## Set up logging configuration
logging.basicConfig(
	stream=sys.stdout,
	level=logging.INFO,
	format='%(message)s', # %(asctime)s %(levelname)s:
	force=True
)


## Functions
def process_dataset(dataset: str, variant_set: str, vcf_suffix: str = ".vcf.gz") -> None:
	"""
	Process a dataset to generate master ground-truth variant tables for FFPE samples.

	For each FFPE sample, compares variants to matched frozen samples from the same case,
	marks variants present in any frozen sample as 'truth', and writes the result to disk.

	Args:
		dataset: Dataset identifier.
		variant_set: Variant set identifier.
		vcf_suffix: Suffix for VCF files (default: '.vcf.gz').
	"""
	logging.info(f"Processing dataset: {dataset}, variant set: {variant_set}")

	# Find all VCF file paths
	ffpe_paths = sorted(glob.glob(str(
		repo_root / "vcf" / dataset / variant_set / "*" / f"*{vcf_suffix}"
	)))
	logging.info(f"\tFound {len(ffpe_paths)} FFPE VCF files")
	if not ffpe_paths:
		raise RuntimeError(
			f"No FFPE VCF files found for {dataset}/{variant_set}"
		)

	## Declare Fresh Frozen dataset and variant set name
	ff_set = variant_set
	ff_dataset = {
		"FFX": "WES",
		"FFG": "WGS"
	}

	## Glob Fresh Frozen VCF paths
	ff_paths = sorted(glob.glob(str(
		repo_root / "vcf" / ff_dataset[dataset] / ff_set / "*" / "*.vcf.gz"
	)))
	logging.info(f"\tFound {len(ff_paths)} matched FF samples")
	if not ff_paths:
		raise RuntimeError(
			f"No matched FF VCF files found for {ff_dataset[dataset]}/{ff_set}"
		)

	# Read and filter each frozen sample once, then join against every FFPE sample
	ff_frames = []
	for j, ff_sample_path in enumerate(ff_paths, start=1):
		ff_sample = Path(ff_sample_path).parent.name
		ff_col_name = f"in_ff_{j}"
		logging.info(f"\tReading frozen sample {j}: {ff_sample}")
		ff = (
			read_variants(ff_sample_path)
			.pipe(snv_filter)
			.select(["chrom", "pos", "ref", "alt"])
			.with_columns(pl.lit(True).alias(ff_col_name))
		)
		ff_frames.append((ff_sample, ff_col_name, ff))

	for i, path in enumerate(ffpe_paths, start=1):
		# Extract FFPE sample name and case ID
		ffpe_sample_name = Path(path).parent.name

		logging.info(f"\t{i}. Processing FFPE sample: {ffpe_sample_name}")

		# Read and filter FFPE variants
		ffpe = (
			read_variants(path)
			.pipe(snv_filter)
			.select(["chrom", "pos", "ref", "alt"])
		)

		logging.info(f"\t\t{len(ff_paths)} matched FF samples found.")

		for j, (ff_sample, ff_col_name, ff) in enumerate(ff_frames, start=1):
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
		outdir = (
			repo_root / "ground-truth" / "individual" / dataset
			/ variant_set / ffpe_sample_name
		)
		outdir.mkdir(parents=True, exist_ok=True)
		outpath = outdir / f"{ffpe_sample_name}.ground-truth.parquet"
		ffpe.write_parquet(outpath)
		logging.info(f"\t\tGround-truth written to: {outpath}\n")


def main() -> None:
	parser = argparse.ArgumentParser(description=__doc__)
	parser.add_argument("--dataset", default=None)
	parser.add_argument("--variant-set", default=None)
	args = parser.parse_args()

	### Master superset variant sets: interval-filtered branches reuse these tables
	if args.dataset is None and args.variant_set is None:
		process_dataset("FFG", "mutect2-tn_filtered_pass-orientation")
		process_dataset("FFX", "mutect2-tn_filtered_pass-orientation-exome")
		return

	if not args.dataset or not args.variant_set:
		parser.error("--dataset and --variant-set are required when arguments are supplied")
	process_dataset(args.dataset, args.variant_set)


if __name__ == "__main__":
	main()

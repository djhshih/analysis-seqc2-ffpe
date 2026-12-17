#!/usr/bin/env python3
"""Build SEQC2 high/medium-confidence ground-truth tables for SEQC2 FFPE samples.

For each FFPE sample, the master table is built once on the superset variant set
and annotated against the combined SEQC2 PASS;HighConf and PASS;MedConf variant
list. Interval-filtered branches only remove variants, so they reuse the master
table and evaluation restricts it to the variants present in each branch.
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

### This grabs the SEQC2 ground truth files to the current directory
sys.path.append(str(Path(__file__).resolve().parent))
import get_high_conf  # noqa: E402,F401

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

	For each FFPE sample, compares variants to the combined SEQC2 high- and
	medium-confidence variant list, marks variants present in the list as 'truth',
	and writes the result to disk.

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

	## ground truth path (SEQC2 PASS;HighConf + PASS;MedConf)
	high_conf_path = (
		repo_root / "ground-truth" / "from-seqc"
		/ "seqc2_ground-truth_snv_pass-high-med-conf.tsv"
	)
	truth_table = pl.read_csv(str(high_conf_path), separator="\t")
	filters = sorted(truth_table["filter"].unique().to_list())
	logging.info(f"\tGround-truth list filters: {filters}")
	for required_filter in ("PASS;HighConf", "PASS;MedConf"):
		if required_filter not in filters:
			raise RuntimeError(
				f"Required filter {required_filter} missing from {high_conf_path}"
			)
	truth_table = truth_table.drop("filter").with_columns(
		pl.lit(True).alias("truth")
	)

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

		# Mark high/medium confidence variants as true
		logging.info(f"\t\tComparing with high/medium confidence variant list: {high_conf_path}")
		# Join FFPE and high confidence variants on variant coordinates
		ffpe = (
			ffpe
			.join(truth_table, how="left", on=["chrom", "pos", "ref", "alt"])
			.with_columns(pl.col("truth").fill_null(False))
		)

		# Write ground-truth table to output directory
		outdir = (
			repo_root / "ground-truth" / "from-seqc" / dataset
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

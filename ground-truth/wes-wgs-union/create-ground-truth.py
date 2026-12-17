#!/usr/bin/env python3
"""Build FFPE-vs-fresh-frozen union ground-truth tables for SEQC2.

For each FFPE tumour, the ground truth is the union of variants seen in all
matched fresh-frozen WES and WGS samples. The master table is built once per
dataset on the base variant set. Interval-filtered branches only remove
variants, so they reuse the master table and evaluation restricts it to the
variants present in each branch.

Depth-filtered branches can change the frozen-normal variant set as well, so
they are not covered by the default master-table calls below.
"""

from __future__ import annotations

import argparse
import glob
import logging
import sys
from pathlib import Path

import polars as pl

repo_root = Path(__file__).resolve().parents[2]

sys.path.append(str(repo_root / "common-ffpe-snvf/python"))
from common import read_variants, snv_filter  # noqa: E402

logging.basicConfig(
	stream=sys.stdout,
	level=logging.INFO,
	format="%(message)s",
	force=True,
)


def process_dataset(dataset: str, variant_set: str, vcf_suffix: str = ".vcf.gz") -> None:
	"""Create a master ground-truth parquet table for all FFPE samples."""
	logging.info(f"Processing dataset: {dataset}, variant set: {variant_set}")

	ffpe_paths = sorted(glob.glob(
		f"{repo_root}/vcf/{dataset}/{variant_set}/*/*{vcf_suffix}"
	))
	logging.info(f"\tFound {len(ffpe_paths)} FFPE VCF files")

	# WES and WGS fresh-frozen calls are pooled for the union truth table.
	wes_ff_set = (
		variant_set.replace("orientation", "orientation-exome")
		if "exome" not in variant_set and dataset == "FFG"
		else variant_set
	)
	wgs_ff_set = variant_set.replace("-exome", "")

	ff_paths = sorted(
		glob.glob(f"{repo_root}/vcf/WES/{wes_ff_set}/*/*.vcf.gz") +
		glob.glob(f"{repo_root}/vcf/WGS/{wgs_ff_set}/*/*.vcf.gz")
	)

	for i, path in enumerate(ffpe_paths, start=1):
		ffpe_sample_name = Path(path).parent.name
		logging.info(f"\t{i}. Processing FFPE sample: {ffpe_sample_name}")

		ffpe = (
			read_variants(path)
			.pipe(snv_filter)
			.select(["chrom", "pos", "ref", "alt"])
		)

		logging.info(f"\t\t{len(ff_paths)} matched FF samples found.")
		for j, ff_sample_path in enumerate(ff_paths, start=1):
			ff_sample = Path(ff_sample_path).parent.name
			ff_col_name = f"in_ff_{j}"
			logging.info(f"\t\t\tComparing with frozen sample {j}: {ff_sample}")
			ff = (
				read_variants(ff_sample_path)
				.pipe(snv_filter)
				.with_columns(pl.lit(True).alias(ff_col_name))
			)
			ffpe = (
				ffpe
				.join(ff, how="left", on=["chrom", "pos", "ref", "alt"])
				.with_columns(pl.col(ff_col_name).fill_null(False))
			)

		ff_cols = [col for col in ffpe.columns if "in_ff_" in col]
		ffpe = ffpe.with_columns(pl.any_horizontal(ff_cols).alias("truth"))

		outdir = (
			repo_root / "ground-truth" / "wes-wgs-union" / dataset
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

	if args.dataset is None and args.variant_set is None:
		process_dataset("FFG", "mutect2-tn_filtered_pass-orientation")
		process_dataset("FFX", "mutect2-tn_filtered_pass-orientation-exome")
		return

	if not args.dataset or not args.variant_set:
		parser.error("--dataset and --variant-set are required when arguments are supplied")
	process_dataset(args.dataset, args.variant_set)


if __name__ == "__main__":
	main()

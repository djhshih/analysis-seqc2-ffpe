#!/usr/bin/env python
import os
import sys
from pathlib import Path

import polars as pl

repo_root = Path(__file__).resolve().parents[2]
# Local dependencies
sys.path.append(str(repo_root / "common-ffpe-snvf/python"))
from common import read_variants


## Main
snv_gt_path = (
	repo_root / "data" / "release" / "latest"
	/ "high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"
)
gt_outdir = repo_root / "ground-truth" / "from-seqc"
os.makedirs(gt_outdir, exist_ok=True)

snv_gt = read_variants(
	str(snv_gt_path), columns=["#CHROM", "POS", "REF", "ALT", "FILTER"]
)
snv_gt_pass_hc = snv_gt.filter(pl.col("filter") == "PASS;HighConf")

snv_gt.write_csv(
	str(gt_outdir / "seqc2_ground-truth_snv_pass-high-med-conf.tsv"),
	separator="\t",
)
snv_gt_pass_hc.write_csv(
	str(gt_outdir / "seqc2_ground-truth_snv_pass-high-conf.tsv"),
	separator="\t",
)

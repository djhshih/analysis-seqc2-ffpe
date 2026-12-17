#!/usr/bin/env Rscript
source("eval_common.R")

# FFG WGS blacklist branch.
run_model_eval(
	"deepsomatic",
	"FFG",
	"mutect2-tn_filtered_pass-orientation-blacklist"
)

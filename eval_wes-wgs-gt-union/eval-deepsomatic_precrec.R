#!/usr/bin/env Rscript
source("eval_common.R")

# FFX WES branches. The master exome truth table covers the interval-filtered
# blacklist branch as well.
run_model_eval(
	"deepsomatic",
	"FFX",
	"mutect2-tn_filtered_pass-orientation-exome"
)

run_model_eval(
	"deepsomatic",
	"FFX",
	"mutect2-tn_filtered_pass-orientation-exome-blacklist"
)

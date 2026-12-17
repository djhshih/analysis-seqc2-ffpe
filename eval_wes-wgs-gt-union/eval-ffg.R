#!/usr/bin/env Rscript
source("eval_common.R")

# SEQC2 WGS target.  MicroSEC is not available for WGS, so this is the
# blacklist set.  FIFA and GATK-FBOB now have FFG outputs from the staged BAMs.
variant_set <- "mutect2-tn_filtered_pass-orientation-blacklist"

for (model in c(
	"ffperase",
	"ffpolish",
	"gatk-obmm",
	"ideafix-xgboost",
	"mobsnvf",
	"sobdetector",
	"vafsnvf",
	"fifa",
	"gatk-fbob",
	"firevat",
	"deepsomatic"
)) {
	message("\n### ", toupper(model), " | ", variant_set, " ###")
	run_model_eval(model, "FFG", variant_set)
}

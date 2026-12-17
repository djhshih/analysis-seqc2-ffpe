#!/usr/bin/env Rscript
source("eval_common.R")

# WES targets (FIREVAT is run on the exome-blacklist set)
run_model_eval("firevat", "FFX", "mutect2-tn_filtered_pass-orientation")
run_model_eval("firevat", "FFX", "mutect2-tn_filtered_pass-orientation-exome")
run_model_eval("firevat", "FFX", "mutect2-tn_filtered_pass-orientation-exome-blacklist")
run_model_eval("firevat", "FFX", "mutect2-tn_filtered_pass-orientation-exome-blacklist-micr1234")

# WGS targets (FIREVAT run on the blacklist set; MicroSEC is not available for WGS data)
run_model_eval("firevat", "FFG", "mutect2-tn_filtered_pass-orientation-blacklist")

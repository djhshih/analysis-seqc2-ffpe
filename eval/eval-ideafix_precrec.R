#!/usr/bin/env Rscript
source("eval_common.R")

# WES exome-targeted branches
run_model_eval("ideafix-xgboost", "FFX", "mutect2-tn_filtered_pass-orientation-exome")
run_model_eval("ideafix-xgboost", "FFX", "mutect2-tn_filtered_pass-orientation-exome-blacklist")
run_model_eval("ideafix-xgboost", "FFX", "mutect2-tn_filtered_pass-orientation-exome-blacklist-micr1234")

# WGS blacklist target
run_model_eval("ideafix-xgboost", "FFG", "mutect2-tn_filtered_pass-orientation-blacklist")

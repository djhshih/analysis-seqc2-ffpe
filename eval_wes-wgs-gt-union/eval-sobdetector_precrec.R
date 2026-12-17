#!/usr/bin/env Rscript
source("eval_common.R")

# WES exome-targeted sets
run_model_eval("sobdetector", "FFX", "mutect2-tn_filtered_pass-orientation-exome")
run_model_eval("sobdetector", "FFX", "mutect2-tn_filtered_pass-orientation-exome-blacklist")
run_model_eval("sobdetector", "FFX", "mutect2-tn_filtered_pass-orientation-exome-blacklist-micr1234")

# WES pass-only set (commented out for now)
# run_model_eval("sobdetector", "FFX", "mutect2-tn_filtered_pass-orientation")

# WGS targets have no exome set; BAMs are not available on this server yet.
# run_model_eval("sobdetector", "FFG", "mutect2-tn_filtered_pass-orientation")
# run_model_eval("sobdetector", "FFG", "mutect2-tn_filtered_pass-orientation-blacklist")

# Other deviating sets (uncomment to run)
# run_model_eval("sobdetector", "FFX", "mutect2-tn_filtered_pass-orientation-dp20")
# run_model_eval("sobdetector", "FFX", "mutect2-tn_filtered_pass-orientation-dp20-blacklist")
# run_model_eval("sobdetector", "FFX", "mutect2-tn_filtered_pass-orientation-exomeExact")

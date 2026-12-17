## This script is used to combine the results after evaluation of the ffpe filtering models
library(io)
source("../common-ffpe-snvf/R/eval.R")

## Dataset specific
eval_dirs = c(
	"FFX/mutect2-tn_filtered_pass-orientation-exome-blacklist-micr1234",
	"FFX/mutect2-tn_filtered_pass-orientation-exome-blacklist",
	"FFX/mutect2-tn_filtered_pass-orientation-exome",
	# WES pass-only set (commented out for now)
	# "FFX/mutect2-tn_filtered_pass-orientation"
	# WGS sets (BAMs not available on this server yet)
	"FFG/mutect2-tn_filtered_pass-orientation-blacklist"
	# Other deviating sets:
	# "FFX/mutect2-tn_filtered_pass-orientation-dp20",
	# "FFX/mutect2-tn_filtered_pass-orientation-dp20-blacklist",
	# "FFX/mutect2-tn_filtered_pass-orientation-exomeExact",
	# "FFX/mutect2-tn_filtered_pass-orientation-exomeExact-blacklist"
)

## List name of models that were evaluated. 
models <- c("all-models", "mobsnvf", "vafsnvf", "sobdetector", "gatk-obmm", "microsec", "ideafix-xgboost", "ideafix-rf", "ideafix", "ffpolish", "ffperase", "fifa", "firevat", "gatk-fbob", "deepsomatic")

for (eval_dir in eval_dirs){

	message(sprintf("Processing eval_dir: %s", eval_dir))

	eval_dir <- file.path(eval_dir, "roc-prc-auc/precrec")

	## Combine the AUC table for each sample and overall eval i.e all sample, liver samples, colon samples
	message("Combining AUCs")
	auc_paths <- list.files(eval_dir, pattern = "_auc_table.tsv", recursive = TRUE, full.names = TRUE)
	auc_paths <- auc_paths[!grepl("combined", auc_paths)]

	auc <- do.call(
		rbind,
		lapply(
			auc_paths,
			read.delim
		)
	)

	auc <- auc[order(auc$sample_name, auc$model),]

	qwrite(auc, file.path(eval_dir, "combined_auc_table.tsv"))


	## List samples based on their path
	roc_path <- list_coordinates(eval_dir, "_roc_coordinates")
	to_remove <- c(paste("", models, sep = "_"), '_roc_coordinates.tsv','_prc_coordinates.tsv')
	to_remove <- c(to_remove, '_roc_coordinates.parquet', '_prc_coordinates.parquet')

	# Remove model names and coordinate suffixes to get sample names
	samples <- unique(sapply(
		roc_path, 
		function(i) {
			sample_name <- basename(i)
			for (suffix in to_remove) {
				sample_name <- gsub(suffix, "", sample_name, fixed = TRUE)
			}
			return(sample_name)
		}, 
		USE.NAMES = FALSE
	))

	# Combine ROC and PRC results for all models within each sample
	message("Combining ROC and PRC results for the evaluated model within each sample:")
	for (sample in samples){

		message(sample)
		paths <- c(list_coordinates(eval_dir, "_roc_coordinates"), list_coordinates(eval_dir, "_prc_coordinates"))
		paths <- paths[startsWith(basename(paths), paste0(sample, "_"))]

		## Combine ROC
		roc_paths <- paths[grepl("_roc_coordinates\\.(tsv|parquet)$", paths)]
		roc_paths <- roc_paths[!grepl("all-models_roc_coordinates\\.(tsv|parquet)$", roc_paths)]
		
		roc <- do.call(
			rbind,
			lapply(roc_paths, read_coordinates)
		)

		dir <- dirname(roc_paths[1])
		write_coordinates(roc, file.path(dir, sprintf("%s_all-models_roc_coordinates.parquet", sample)))


		# Combine PRC
		prc_paths <- paths[grepl("_prc_coordinates\\.(tsv|parquet)$", paths)]
		prc_paths <- prc_paths[!grepl("all-models_prc_coordinates\\.(tsv|parquet)$", prc_paths)]
		
		prc <- do.call(
			rbind,
			lapply(prc_paths, read_coordinates)
		)

		dir <- dirname(prc_paths[1])
		write_coordinates(prc, file.path(dir, sprintf("%s_all-models_prc_coordinates.parquet", sample)))

	}

	message("Done.")

}


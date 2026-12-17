#!/usr/bin/env Rscript

# Shared evaluation driver for the SEQC2 FFPE SNV-filter models.
# Per-model scripts provide the dataset and variant sets explicitly.
# This tree evaluates against the SEQC2 HighConf + MedConf ground truth.

project_root <- normalizePath("..", mustWork = TRUE)
source(file.path(project_root, "common-ffpe-snvf", "R", "eval.R"))

eval_root <- "eval_seqc2-gt"
ground_truth_source <- "from-seqc"

model_snvf_ext <- c(
	mobsnvf = "snv",
	vafsnvf = "snv",
	sobdetector = "snv",
	ideafix = "tsv",
	"ideafix-xgboost" = "tsv",
	"ideafix-rf" = "tsv",
	ffpolish = "tsv",
	ffperase = "tsv",
	"gatk-obmm" = "tsv",
	fifa = "tsv",
	firevat = "tsv",
	"gatk-fbob" = "tsv",
	deepsomatic = "tsv"
)

master_ground_truth_variant_set <- c(
	FFG = "mutect2-tn_filtered_pass-orientation",
	FFX = "mutect2-tn_filtered_pass-orientation-exome"
)

#' Read a ground-truth table, preferring parquet over legacy TSV.
read_ground_truth <- function(ground_truth_dir, sample_name) {
	parquet_path <- file.path(
		ground_truth_dir, sample_name,
		paste0(sample_name, ".ground-truth.parquet")
	)
	tsv_path <- file.path(
		ground_truth_dir, sample_name,
		paste0(sample_name, ".ground-truth.tsv")
	)
	path <- if (file.exists(parquet_path)) parquet_path else tsv_path
	if (!file.exists(path)) {
		stop(sprintf(
			"Ground-truth table not found for %s at %s or %s",
			sample_name, parquet_path, tsv_path
		))
	}
	df <- if (grepl("\\.parquet$", path)) {
		as.data.frame(arrow::read_parquet(path))
	} else {
		as.data.frame(arrow::read_delim_arrow(path, delim = "\t"))
	}
	df$truth <- as.logical(df$truth)
	df
}

#' Run one model on one dataset/variant set.
run_model_eval <- function(
	model_name,
	dataset,
	variant_set,
	snvf_ext = NULL
) {
	if (is.null(snvf_ext)) {
		snvf_ext <- model_snvf_ext[[model_name]]
	}
	if (is.null(snvf_ext) || is.na(snvf_ext)) {
		stop(sprintf("No SNVF extension configured for model: %s", model_name))
	}

	model_dir <- if (grepl("ideafix", model_name)) {
		unlist(strsplit(model_name, "-"))[1]
	} else {
		model_name
	}

	ffpe_snvf_dir <- file.path(project_root, "ffpe-snvf")
	outdir_root <- file.path(
		project_root, eval_root, dataset, variant_set
	)
	gt_set <- master_ground_truth_variant_set[[dataset]]
	ground_truth_dir <- file.path(
		project_root, "ground-truth", ground_truth_source, dataset, gt_set
	)

	snvf_paths <- Sys.glob(file.path(
		ffpe_snvf_dir, dataset, variant_set, model_dir,
		sprintf("*/*.%s.%s", model_name, snvf_ext)
	))
	if (length(snvf_paths) == 0) {
		warning(sprintf(
			"No %s result files for %s / %s; skipping evaluation",
			model_name, dataset, variant_set
		), call. = FALSE)
		return(invisible(NULL))
	}
	message(sprintf(
		"Evaluating %s on %s / %s: %d files",
		model_name, dataset, variant_set, length(snvf_paths)
	))

	for (snvf_path in snvf_paths) {
		sample_name <- basename(dirname(snvf_path))
		ground_truth <- tryCatch(
			read_ground_truth(ground_truth_dir, sample_name),
			error = function(e) {
				warning(conditionMessage(e), call. = FALSE)
				NULL
			}
		)
		if (is.null(ground_truth)) {
			next
		}

		d <- preprocess_filter(arrow::read_delim_arrow(snvf_path, delim = "\t"), model_name)
		d <- merge(ground_truth, d, by = c("chrom", "pos", "ref", "alt"))

		if (nrow(d[d$truth, ]) == 0) {
			message(sprintf("  No true labels for %s; writing scores only", sample_name))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}
		if (nrow(d[!d$truth, ]) == 0) {
			message(sprintf("  No false labels for %s; writing scores only", sample_name))
			write_sample_eval(d, NULL, outdir_root, sample_name, model_name)
			next
		}

		res <- evaluate_filter(d, model_name, sample_name)
		write_sample_eval(d, res, outdir_root, sample_name, model_name)
	}

	# Overall evaluation
	score_paths <- list.files(
		file.path(outdir_root, "model-scores_truths"),
		pattern = sprintf("_%s-scores_truths.parquet$", model_name),
		recursive = TRUE,
		full.names = TRUE
	)
	# Use only per-sample tables.  Root-level all-samples/all-tissue tables are
	# outputs of a previous overall evaluation and may have an older schema.
	score_paths <- score_paths[
		basename(dirname(score_paths)) != "model-scores_truths"
	]
	if (length(score_paths) == 0) {
		warning("No score/truth tables found; skipping overall evaluation.", call. = FALSE)
		return(invisible(NULL))
	}

	all_score_truth <- do.call(rbind, lapply(score_paths, function(path) {
		d <- read_scores_truth(path)
		if (is.null(d)) return(NULL)
		d$sample_name <- sub(
			sprintf("_%s-scores_truths\\.parquet$", model_name), "",
			basename(path)
		)
		d
	}))

	if (is.null(all_score_truth) || nrow(all_score_truth) == 0) {
		return(invisible(NULL))
	}

	overall_res <- evaluate_filter(all_score_truth, model_name, "all-samples")
	write_overall_eval(all_score_truth, overall_res, outdir_root, "all-samples", model_name)

	invisible(NULL)
}

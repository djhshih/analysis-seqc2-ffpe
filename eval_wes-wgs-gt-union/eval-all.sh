#!/usr/bin/env bash

set -euox pipefail

Rscript eval-ffpolish_precrec.R
Rscript eval-ffperase_precrec.R
Rscript eval-gatk-obmm_precrec.R
Rscript eval-ideafix_precrec.R
Rscript eval-mobsnvf_precrec.R
Rscript eval-sobdetector_precrec.R
Rscript eval-vafsnvf_precrec.R
Rscript eval-fifa_precrec.R
Rscript eval-gatk-fbob_precrec.R
Rscript eval-firevat_precrec.R
Rscript eval-ffg.R
Rscript eval-deepsomatic_precrec.R
Rscript combine_results.R
Rscript make-plots.R


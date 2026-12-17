#!/usr/bin/env bash
#SBATCH --job-name=seqc2_ffg_eval_full
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-seqc2-ffpe/eval_wes-wgs-gt-union

echo "Start: $(date)"
echo "Evaluating FFG target"
Rscript eval-ffg.R
echo "Combining results"
Rscript combine_results.R
echo "Making plots"
Rscript make-plots.R
echo "End: $(date)"

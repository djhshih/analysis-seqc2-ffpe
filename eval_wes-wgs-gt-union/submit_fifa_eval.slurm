#!/usr/bin/env bash
#SBATCH --job-name=seqc2_fifa_eval
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

set -euo pipefail

REPO_ROOT="/home/moyukh/storage_dshihlab/repos/analysis-seqc2-ffpe"

echo "Start: $(date)"

echo "Filtering FIFA into SEQC2 WES target sets"
cd "$REPO_ROOT/ffpe-snvf"
python filter_fifa_results.py
python filter_fbob_results.py

echo "Evaluating SEQC2 WES sets"
cd "$REPO_ROOT/eval_wes-wgs-gt-union"
bash eval-all.sh

echo "End: $(date)"

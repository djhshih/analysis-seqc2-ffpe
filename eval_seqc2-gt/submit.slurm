#!/usr/bin/env bash
#SBATCH --job-name=seqc2_seqc2gt_eval
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=moyukh@hku.hk
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=sbatch_log/%x_%j.out
#SBATCH --error=sbatch_log/%x_%j.err

source ~/.bashrc || true
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate bio

set -euo pipefail

cd /home/moyukh/storage_dshihlab/repos/analysis-seqc2-ffpe/eval_seqc2-gt

echo "Start: $(date)"
bash eval-all.sh
echo "End: $(date)"

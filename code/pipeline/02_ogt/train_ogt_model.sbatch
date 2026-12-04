#!/bin/bash
#SBATCH --job-name=ogt_refit
#SBATCH --partition=short
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --array=0-9
#SBATCH --output=train_%a.log
set -e
module load python/3.11.4
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
cd "$OGT_MODEL_DIR"
python3 "$PIPELINE/02_ogt/train_ogt_model.py" "${SLURM_ARRAY_TASK_ID}"

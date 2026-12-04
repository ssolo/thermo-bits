#!/bin/bash
#SBATCH --job-name=thermo_rb
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-59
#SBATCH --requeue
#SBATCH --output=logs/rb_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# mutational robustness of alignment columns (robust_cols.py): thermophiles against mesophiles at n = 8, 6, 4 sequences per class,
# 20 tasks over the families for each n
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p rb logs
NS=(8 6 4); N=${NS[$((SLURM_ARRAY_TASK_ID / 20))]}; K=$((SLURM_ARRAY_TASK_ID % 20))
o=rb/res_tm_n${N}_$K.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/robust_cols.py pred/fam_Bacteria/aln $o.tmp $N 100 ogt:60-200 ogt:20-40.01 - - $K 20 && mv $o.tmp $o

#!/bin/bash
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_reg2
#SBATCH --array=0-79
#SBATCH --requeue
#SBATCH -o logs/reg2.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# information per domain of random samples against temperature, genome size, GC and dN/dS together (analyze_reg2.py, reg_fit2.py)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p reg2
o=reg2/res_n8.part$SLURM_ARRAY_TASK_ID.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/analyze_reg2.py pred/fam_Bacteria/aln $o.tmp 8 2000 chains.tsv cov_dnds.tsv $SLURM_ARRAY_TASK_ID 80 && mv $o.tmp $o

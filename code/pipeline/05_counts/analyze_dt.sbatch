#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_dt
#SBATCH --array=0-3
#SBATCH -o logs/dt.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# predicted minimal doubling time (Phydon database, GTDB r220 species representatives) among mesophiles: slow (top quarter) against fast (bottom quarter)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p x
P=pred/fam_Bacteria/aln; ME=ogt:20-40.01
TAG=(dtg_slow_fast dtg_slow_fast_tm dtc_slow_fast dtc_slow_fast_tm); V=(dt_grodon dt_grodon dt_combo dt_combo); T=(- chains.tsv - chains.tsv)
i=$SLURM_ARRAY_TASK_ID; o=x/res_${TAG[$i]}.tsv
[ -s "$o" ] && exit 0
python3 $PIPELINE/05_counts/analyze_x.py $P $o.tmp 8 200 $ME,${V[$i]}:q0.75-q1 $ME,${V[$i]}:q0-q0.25 ${T[$i]} cov_dt.tsv && mv $o.tmp $o

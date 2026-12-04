#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_tb
#SBATCH --array=0-8
#SBATCH -o logs/tb.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# bits against growth temperature in narrow bins, predicted temperatures, n=8, orders matched within phyla
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p tb
A=${1:-pred/fam_Bacteria/aln}; TAG=${2:-cog}; N=${3:-8}
H=(50-55 55-60 60-65 65-70 70-80 80-130 33-40.01 50-55 60-70)
M=(20-40.01 20-40.01 20-40.01 20-40.01 20-40.01 20-40.01 20-28 20-30 30-40.01)
i=$SLURM_ARRAY_TASK_ID
o=tb/res_${TAG}_n${N}_${H[$i]}_vs_${M[$i]}.tsv
[ -s "$o" ] && exit 0
python3 $PIPELINE/05_counts/analyze_tb.py $A $o.tmp $N 200 ${H[$i]} ${M[$i]} && mv $o.tmp $o

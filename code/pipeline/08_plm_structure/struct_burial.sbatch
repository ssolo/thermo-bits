#!/bin/bash
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -J thermo_sb
#SBATCH --array=0-2
#SBATCH -o logs/sb.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
W=$THERMO_WORK; cd $W
P=pred/fam_Bacteria/aln
case $SLURM_ARRAY_TASK_ID in
0) python3 $PIPELINE/08_plm_structure/struct_burial.py st/hits.tsv $P st/burial.tsv ;;
1) PERCOL=1 python3 $PIPELINE/05_counts/analyze_x.py $P st/percol_hot60_n16.tsv 16 200 ogt:60-200 ogt:20-40.01 - - ;;
2) PERCOL=1 python3 $PIPELINE/05_counts/analyze_x.py $P st/percol_hot60_n8_tm.tsv 8 200 ogt:60-200 ogt:20-40.01 chains.tsv - ;;
esac

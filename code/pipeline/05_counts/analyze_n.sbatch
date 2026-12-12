#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_n
#SBATCH --array=0-9
#SBATCH -o logs/n.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch analyze_n.sbatch   (nmax 64, 10 chunks of families); resume-safe
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p nl
k=$SLURM_ARRAY_TASK_ID
o=nl/res_ladder_nmax64.part$k.tsv
[ -e "$o.done" ] && exit 0
python3 $PIPELINE/05_counts/analyze_n.py pred/fam_Bacteria/aln $o.tmp 64 100 TH $k 10 && mv $o.tmp $o && touch $o.done

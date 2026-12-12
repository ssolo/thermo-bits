#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_mp
#SBATCH --array=0-39
#SBATCH -o logs/mp.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch analyze_mp.sbatch <alndir> <tag>   (4 values of n x 10 chunks of families; resume-safe)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p mp
A=${1:-pred/fam_Bacteria/aln}; TAG=${2:-cog}
NS=(8 16 32 64); RS=(200 200 100 100)
i=$((SLURM_ARRAY_TASK_ID / 10)); k=$((SLURM_ARRAY_TASK_ID % 10))
o=mp/res_${TAG}_hot60_n${NS[$i]}.part$k.tsv
[ -s "$o" ] && [ -e "$o.done" ] && exit 0
python3 $PIPELINE/05_counts/analyze_mp.py $A $o.tmp ${NS[$i]} ${RS[$i]} TH $k 10 && mv $o.tmp $o && touch $o.done

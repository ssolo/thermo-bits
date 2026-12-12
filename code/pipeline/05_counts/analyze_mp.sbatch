#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_mp
#SBATCH --array=0-9
#SBATCH -o logs/mp.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch analyze_mp.sbatch <alndir> <tag> <n>   (10 chunks of families; resume-safe); run with cog 8, cog 16 and pfam 64
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p mp
A=${1:-pred/fam_Bacteria/aln}; TAG=${2:-cog}; N=${3:-8}
R=200; [ $N -gt 16 ] && R=100
k=$SLURM_ARRAY_TASK_ID
o=mp/res_${TAG}_hot60_n$N.part$k.tsv
[ -s "$o" ] && [ -e "$o.done" ] && exit 0
python3 $PIPELINE/05_counts/analyze_mp.py $A $o.tmp $N $R TH $k 10 && mv $o.tmp $o && touch $o.done

#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_size
#SBATCH --array=0-15
#SBATCH -o logs/size.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# trend with genome size among mesophiles: each eighth of genome size (0-7) or of GC content (8-15) against all mesophiles
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p x
P=pred/fam_Bacteria/aln; ME=ogt:20-40.01
Q=(0 0.125 0.25 0.375 0.5 0.625 0.75 0.875 1)
i=$SLURM_ARRAY_TASK_ID; k=$((i % 8)); V=genome_size; [ $i -ge 8 ] && V=gc_percentage
o=x/res_oct_${V}_$k.tsv
[ -s "$o" ] && exit 0
python3 $PIPELINE/05_counts/analyze_x.py $P $o.tmp 8 200 $ME,$V:q${Q[$k]}-q${Q[$((k+1))]} $ME - cov.tsv && mv $o.tmp $o

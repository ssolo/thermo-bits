#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH -J thermo_align
#SBATCH --array=0-31
#SBATCH -o logs/align.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -uo pipefail
W=$THERMO_WORK
D=${1:-fam_Bacteria}
cd $W
module load mafft/7.526
mkdir -p $D/aln
ls $D/*.fa | awk -v k=$SLURM_ARRAY_TASK_ID 'NR%32==k' | while read f; do
  o=$D/aln/$(basename $f .fa).aln
  [ -s "$o" ] && continue
  mafft --auto --thread 8 --quiet $f > $o.tmp && mv $o.tmp $o
done
echo done

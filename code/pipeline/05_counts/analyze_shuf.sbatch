#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -J thermo_shuf
#SBATCH --array=0-19
#SBATCH -o logs/shuf.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# composition control: 2 values of n x 10 chunks of families; resume-safe
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p shuf
TS=(cog_n8 cog_n16); NS=(8 16)
i=$((SLURM_ARRAY_TASK_ID / 10)); k=$((SLURM_ARRAY_TASK_ID % 10))
o=shuf/res_${TS[$i]}.part$k.tsv
[ -e "$o.done" ] && exit 0
python3 $PIPELINE/05_counts/analyze_shuf.py pred/fam_Bacteria/aln $o.tmp ${NS[$i]} 200 TH $k 10 && mv $o.tmp $o && touch $o.done

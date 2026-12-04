#!/bin/bash
#SBATCH --job-name=thermo_d4
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/d4_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# divergence at fourfold degenerate sites, codon usage bias and low bias gene sets for the nearest genome pairs (dnds_4d.py),
# one task per database part; resume safe (a finished part is skipped)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p dnds/d4 logs
k=$(printf "%04d" $SLURM_ARRAY_TASK_ID); o=dnds/d4/part_$k.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/dnds_4d.py dnds/ext_all dnds/nearest_all.tsv $SLURM_ARRAY_TASK_ID $o dnds/core_kos.txt dnds/ext_all_index.tsv dnds/ribosomal_kos.txt

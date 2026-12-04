#!/bin/bash
#SBATCH --job-name=thermo_dnds_p
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/dndsp_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# pairwise dN and dS of each genome against its nearest genome in the GTDB tree (dnds_pairs.py), one task per database part
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p dnds/out logs
k=$(printf "%04d" $SLURM_ARRAY_TASK_ID); o=dnds/out/part_$k.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/dnds_pairs.py dnds/ext nearest_tip.tsv $SLURM_ARRAY_TASK_ID $o

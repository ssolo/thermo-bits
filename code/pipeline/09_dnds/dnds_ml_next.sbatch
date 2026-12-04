#!/bin/bash
#SBATCH --job-name=thermo_dnds_nx
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/dndsnx_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# as dnds_ml_all.sbatch against the next genomes up the tree (next_tip.py); usage: sbatch dnds_ml_next.sbatch <tag>, with
# the neighbour table dnds/next_<tag>.tsv and the output in dnds/ml_next_<tag>; resume safe (a finished part is skipped)
set -euo pipefail
T=$1; W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p dnds/ml_next_$T logs
k=$(printf "%04d" $SLURM_ARRAY_TASK_ID); o=dnds/ml_next_$T/part_$k.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/dnds_ml_all.py dnds/ext_all dnds/next_$T.tsv $SLURM_ARRAY_TASK_ID $o paml/paml-4.10.10-linux-x86_64/src dnds/core_kos.txt dnds/ext_all_index.tsv dnds/ribosomal_kos.txt

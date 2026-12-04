#!/bin/bash
#SBATCH --job-name=thermo_dnds_ma
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/dndsma_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# pairwise dN and dS by PAML codeml and yn00 for every GTDB species representative against its nearest genome (dnds_ml_all.py),
# one task per database part; resume safe (a finished part is skipped)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p dnds/ml_all logs
k=$(printf "%04d" $SLURM_ARRAY_TASK_ID); o=dnds/ml_all/part_$k.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/dnds_ml_all.py dnds/ext_all dnds/nearest_all.tsv $SLURM_ARRAY_TASK_ID $o paml/paml-4.10.10-linux-x86_64/src dnds/core_kos.txt dnds/ext_all_index.tsv dnds/ribosomal_kos.txt

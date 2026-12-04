#!/bin/bash
#SBATCH --job-name=thermo_dnds_m
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/dndsm_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# pairwise dN and dS by PAML codeml and yn00 on concatenated codon alignments (dnds_ml.py), one task per database part
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p dnds/ml logs
k=$(printf "%04d" $SLURM_ARRAY_TASK_ID); o=dnds/ml/part_$k.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/dnds_ml.py dnds/ext nearest_tip.tsv $SLURM_ARRAY_TASK_ID $o paml/paml-4.10.10-linux-x86_64/src dnds/core_kos.txt

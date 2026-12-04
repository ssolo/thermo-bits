#!/bin/bash
#SBATCH --job-name=thermo_dnds_arc
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/dndsarc_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# as dnds_ml_all.sbatch for the Archaea: every tip of the GTDB ar53 tree against its nearest tip (dnds/nearest_arc.tsv);
# resume safe (a finished part is skipped)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p dnds/ml_arc logs
k=$(printf "%04d" $SLURM_ARRAY_TASK_ID); o=dnds/ml_arc/part_$k.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/dnds_ml_all.py dnds/ext_all dnds/nearest_arc.tsv $SLURM_ARRAY_TASK_ID $o paml/paml-4.10.10-linux-x86_64/src dnds/core_kos.txt dnds/ext_all_index.tsv dnds/ribosomal_kos.txt

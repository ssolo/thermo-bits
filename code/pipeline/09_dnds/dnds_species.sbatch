#!/bin/bash
#SBATCH --job-name=thermo_dnds_s
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/dndss_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# dN and dS of species representatives against genomes of the same species fetched from NCBI (dnds_species.py); resume safe,
# resubmit until every chunk reports "pairs to do 0"
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4 Prodigal/2.6.2 ncbi-blast/2.16.0+; mkdir -p dnds/sp logs
python3 $PIPELINE/09_dnds/dnds_species.py dnds/ext dnds/partners.tsv $SLURM_ARRAY_TASK_ID ${NCHUNK:-400} dnds/sp paml/paml-4.10.10-linux-x86_64/src dnds/core_kos.txt

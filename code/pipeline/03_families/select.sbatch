#!/bin/bash
#SBATCH -p short
#SBATCH -t 1:00:00
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -J thermo_select
#SBATCH -o logs/select.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
cd $THERMO_WORK
for d in Bacteria Archaea; do python3 $PIPELINE/03_families/select_fams.py genomes.tsv prot.tsv fam_$d $d; done

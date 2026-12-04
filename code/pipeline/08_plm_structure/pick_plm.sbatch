#!/bin/bash
#SBATCH -p short
#SBATCH -t 0:30:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_pick
#SBATCH -o logs/pick.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
cd $THERMO_WORK
python3 $PIPELINE/08_plm_structure/pick_plm.py pred/fam_Bacteria/aln plm 8 TH 600
python3 $PIPELINE/08_plm_structure/pick_plm.py pred/fam_Bacteria/aln plm16 16 TH 600

#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -J thermo_an2
#SBATCH --array=0-5
#SBATCH -o logs/an2.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
cd $THERMO_WORK/pred
case $SLURM_ARRAY_TASK_ID in
 0) python3 $PIPELINE/05_counts/analyze.py fam_Bacteria/aln res_bac_hot60.tsv 8 200 TH;;
 1) python3 $PIPELINE/05_counts/analyze.py fam_Bacteria/aln res_bac_warm50.tsv 8 200 W;;
 2) python3 $PIPELINE/05_counts/analyze.py fam_Bacteria/aln res_bac_hyper75.tsv 8 200 H;;
 3) python3 $PIPELINE/05_counts/analyze.py fam_Archaea/aln res_arc_hot60.tsv 8 200 TH;;
 4) python3 $PIPELINE/05_counts/analyze.py fam_Archaea/aln res_arc_warm50.tsv 8 200 W;;
 5) python3 $PIPELINE/05_counts/analyze.py fam_Bacteria/aln res_bac_hot60_n16.tsv 16 200 TH;;
esac

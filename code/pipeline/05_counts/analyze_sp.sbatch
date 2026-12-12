#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -J thermo_sp
#SBATCH --array=0-4
#SBATCH -o logs/sp.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p sp
case $SLURM_ARRAY_TASK_ID in
 0) python3 $PIPELINE/05_counts/analyze_sp.py pred/fam_Bacteria/aln sp/res_pred_bac_hot60_n8.tsv 8 200 TH;;
 1) python3 $PIPELINE/05_counts/analyze_sp.py pred/fam_Bacteria/aln sp/res_pred_bac_warm50_n8.tsv 8 200 W;;
 2) python3 $PIPELINE/05_counts/analyze_sp.py fam_Bacteria/aln sp/res_meas_bac_hot60_n8.tsv 8 200 TH;;
 3) python3 $PIPELINE/05_counts/analyze_sp.py fam_Bacteria/aln sp/res_meas_bac_hot60_n6.tsv 6 200 TH;;
 4) python3 $PIPELINE/05_counts/analyze_sp.py fam_Bacteria/aln sp/res_meas_bac_warm50_n6.tsv 6 200 W;;
esac

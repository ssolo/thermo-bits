#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_an3
#SBATCH --array=0-3
#SBATCH -o logs/an3.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
cd $THERMO_WORK/arc2
case $SLURM_ARRAY_TASK_ID in
 0) python3 $PIPELINE/05_counts/analyze_wp.py fam_Archaea/aln res_arc_wp_n6.tsv 6 200 TH;;
 1) python3 $PIPELINE/05_counts/analyze_wp.py fam_Archaea/aln res_arc_wp_n8.tsv 8 200 TH;;
 2) python3 $PIPELINE/05_counts/analyze_wp.py fam_Archaea/aln res_arc_wp_n12.tsv 12 200 TH;;
 3) python3 $PIPELINE/05_counts/analyze_wp.py fam_Archaea/aln res_arc_wp_n8_hyper75.tsv 8 200 H;;
esac

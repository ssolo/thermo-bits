#!/bin/bash
#SBATCH --job-name=thermo_bd
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-13
#SBATCH --requeue
#SBATCH --output=logs/bd_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# information per domain against dN/dS (PAML codeml, core genes, pairs with dS 0.1 to 1.2, column omega of cov_dnds.tsv):
# thermophiles against mesophiles inside dN/dS classes, and high against low dN/dS among mesophiles (also at matched genome size)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p bd logs
P=pred/fam_Bacteria/aln; M=ogt:20-40.01; T=ogt:60-200; S=genome_size:1500000-3500000
LO=omega:0-0.06; HI=omega:0.06-9; ANY=omega:0-9
J=(
"tm_any_n8|$T,$ANY|$M,$ANY|8"
"tm_lo_n6|$T,$LO|$M,$LO|6"
"tm_hi_n6|$T,$HI|$M,$HI|6"
"tm_lo_n4|$T,$LO|$M,$LO|4"
"tm_hi_n4|$T,$HI|$M,$HI|4"
"tm_any_n6|$T,$ANY|$M,$ANY|6"
"tm_any_n4|$T,$ANY|$M,$ANY|4"
"m_low_vs_high_n8|$M,omega:0-0.04|$M,omega:0.07-9|8"
"m_low_vs_high_s_n8|$M,omega:0-0.04,$S|$M,omega:0.07-9,$S|8"
"m_low_vs_mid_n8|$M,omega:0-0.04|$M,omega:0.045-0.055|8"
"m_low_vs_vhigh_n8|$M,omega:0-0.035|$M,omega:0.1-9|8"
"m_low_vs_high_s2_n8|$M,omega:0-0.04,genome_size:3000000-5000000|$M,omega:0.07-9,genome_size:3000000-5000000|8"
"t_low_vs_high_n6|$T,$LO|$T,$HI|6"
"t_low_vs_high_n4|$T,$LO|$T,$HI|4"
)
IFS='|' read TAG A B N <<< "${J[$SLURM_ARRAY_TASK_ID]}"
o=bd/res_$TAG.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/analyze_x3.py $P $o.tmp $N 200 $A $B - cov_dnds.tsv && mv $o.tmp $o

#!/bin/bash
#SBATCH --job-name=thermo_bt
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-9
#SBATCH --requeue
#SBATCH --output=logs/bt_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# trend: mesophiles in dN/dS bins against the bin 0.04 to 0.05 (tr), also at genome size 2 to 5 Mb (trs)
# information per domain against dN/dS (PAML codeml, core genes, pairs with dS 0.1 to 1.2, column omega of cov_dnds.tsv):
# thermophiles against mesophiles inside dN/dS classes, and high against low dN/dS among mesophiles (also at matched genome size)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p bd logs
P=pred/fam_Bacteria/aln; M=ogt:20-40.01; T=ogt:60-200; S=genome_size:1500000-3500000
S2=genome_size:2000000-5000000; LO=omega:0-0.06; HI=omega:0.06-9; ANY=omega:0-9
J=(
"tr_b1_n8|$M,omega:0-0.03|$M,omega:0.04-0.05|8"
"tr_b2_n8|$M,omega:0.03-0.04|$M,omega:0.04-0.05|8"
"tr_b4_n8|$M,omega:0.05-0.065|$M,omega:0.04-0.05|8"
"tr_b5_n8|$M,omega:0.065-0.09|$M,omega:0.04-0.05|8"
"tr_b6_n8|$M,omega:0.09-9|$M,omega:0.04-0.05|8"
"trs_b1_n8|$M,omega:0-0.03,$S2|$M,omega:0.04-0.05,$S2|8"
"trs_b2_n8|$M,omega:0.03-0.04,$S2|$M,omega:0.04-0.05,$S2|8"
"trs_b4_n8|$M,omega:0.05-0.065,$S2|$M,omega:0.04-0.05,$S2|8"
"trs_b5_n8|$M,omega:0.065-0.09,$S2|$M,omega:0.04-0.05,$S2|8"
"trs_b6_n8|$M,omega:0.09-9,$S2|$M,omega:0.04-0.05,$S2|8"
)
IFS='|' read TAG A B N <<< "${J[$SLURM_ARRAY_TASK_ID]}"
o=bd/res_$TAG.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/analyze_x3.py $P $o.tmp $N 200 $A $B - cov_dnds.tsv && mv $o.tmp $o

#!/bin/bash
#SBATCH --job-name=thermo_bd
#SBATCH --partition=short
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --array=0-2
#SBATCH --requeue
#SBATCH --output=logs/bd_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# information per domain against dN/dS (PAML codeml, core genes, pairs with dS 0.1 to 1.2, column omega of cov_dnds.tsv):
# thermophiles against mesophiles with any dN/dS and inside the classes below and above 0.06 (n = 6)
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p bd logs
P=pred/fam_Bacteria/aln; M=ogt:20-40.01; T=ogt:60-200
LO=omega:0-0.06; HI=omega:0.06-9; ANY=omega:0-9
J=(
"tm_lo_n6|$T,$LO|$M,$LO|6"
"tm_hi_n6|$T,$HI|$M,$HI|6"
"tm_any_n6|$T,$ANY|$M,$ANY|6"
)
IFS='|' read TAG A B N <<< "${J[$SLURM_ARRAY_TASK_ID]}"
o=bd/res_$TAG.tsv; [ -s "$o" ] && exit 0
python3 $PIPELINE/09_dnds/analyze_x3.py $P $o.tmp $N 200 $A $B - cov_dnds.tsv && mv $o.tmp $o

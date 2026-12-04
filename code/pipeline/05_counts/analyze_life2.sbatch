#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_life2
#SBATCH --array=0-10
#SBATCH -o logs/life2.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# gene repertoire (repair genes, core KEGG orthologues) contrasts among mesophiles (class A against class B), with the permutation control of analyze_x2.py
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p life
P=pred/fam_Bacteria/aln; M=ogt:20-40.01; Y=0.5-1.5; N0=0-0.5; PA=Patescibacteriota
# tag | class A | class B | excluded phyla | n
J=(
"repair|$M,n_repair:24-99|$M,n_repair:0-21||8"
"repair_noPates|$M,n_repair:24-99|$M,n_repair:0-21|$PA|8"
"core|$M,core_frac:q0.75-q1|$M,core_frac:q0-q0.25||8"
"core_noPates|$M,core_frac:q0.75-q1|$M,core_frac:q0-q0.25|$PA|8"
"size_repair_intact|$M,n_repair:24-99,genome_size:q0.75-q1|$M,n_repair:24-99,genome_size:q0-q0.25||8"
"size_repair_intact_noPates|$M,n_repair:24-99,genome_size:q0.75-q1|$M,n_repair:24-99,genome_size:q0-q0.25|$PA|8"
"size_core_intact_noPates|$M,core_frac:0.93-1.01,genome_size:q0.75-q1|$M,core_frac:0.93-1.01,genome_size:q0-q0.25|$PA|8"
"small_repair|$M,genome_size:0-2500000,n_repair:24-99|$M,genome_size:0-2500000,n_repair:0-21||8"
"small_repair_noPates|$M,genome_size:0-2500000,n_repair:24-99|$M,genome_size:0-2500000,n_repair:0-21|$PA|8"
"small_coding_noPates|$M,genome_size:0-2500000,coding_density:q0.75-q1|$M,genome_size:0-2500000,coding_density:q0-q0.25|$PA|8"
"nko|$M,n_ko:q0.75-q1|$M,n_ko:q0-q0.25||8"
)
IFS='|' read TAG A B XP N <<< "${J[$SLURM_ARRAY_TASK_ID]}"
o=life/res_$TAG.tsv; [ -s "$o" ] && exit 0
export EXCL_PHYLA=$XP
python3 $PIPELINE/05_counts/analyze_x2.py $P $o.tmp $N 200 $A $B - cov_life2.tsv && mv $o.tmp $o

#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_life3
#SBATCH --array=0-8
#SBATCH -o logs/life3.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# predicted oxygen use (aerobe probability from COG presence) contrasts among mesophiles (class A against class B), with the permutation control of analyze_x2.py
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p life
P=pred/fam_Bacteria/aln; M=ogt:20-40.01; Y=0.5-1.5; N0=0-0.5; PA=Patescibacteriota
# tag | class A | class B | excluded phyla | n
J=(
"ox|$M,p_aerobe:0.8-1.01|$M,p_aerobe:0-0.2||8"
"ox_noPates|$M,p_aerobe:0.8-1.01|$M,p_aerobe:0-0.2|$PA|8"
"ox_size3_45|$M,genome_size:3000000-4500000,p_aerobe:0.8-1.01|$M,genome_size:3000000-4500000,p_aerobe:0-0.2||8"
"ox_size2_3|$M,genome_size:2000000-3000000,p_aerobe:0.8-1.01|$M,genome_size:2000000-3000000,p_aerobe:0-0.2||8"
"ox_size45_7|$M,genome_size:4500000-7000000,p_aerobe:0.8-1.01|$M,genome_size:4500000-7000000,p_aerobe:0-0.2||8"
"size_aerobes|$M,p_aerobe:0.8-1.01,genome_size:q0.75-q1|$M,p_aerobe:0.8-1.01,genome_size:q0-q0.25||8"
"size_anaerobes|$M,p_aerobe:0-0.2,genome_size:q0.75-q1|$M,p_aerobe:0-0.2,genome_size:q0-q0.25||8"
"size_anaerobes_noPates|$M,p_aerobe:0-0.2,genome_size:q0.75-q1|$M,p_aerobe:0-0.2,genome_size:q0-q0.25|$PA|8"
"nko_aerobes|$M,p_aerobe:0.8-1.01,n_ko:q0.75-q1|$M,p_aerobe:0.8-1.01,n_ko:q0-q0.25||8"
)
IFS='|' read TAG A B XP N <<< "${J[$SLURM_ARRAY_TASK_ID]}"
o=life/res_$TAG.tsv; [ -s "$o" ] && exit 0
export EXCL_PHYLA=$XP
python3 $PIPELINE/05_counts/analyze_x2.py $P $o.tmp $N 200 $A $B - cov_life3.tsv && mv $o.tmp $o

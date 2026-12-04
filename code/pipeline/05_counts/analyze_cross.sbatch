#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_cross
#SBATCH --array=0-28
#SBATCH -o logs/cross.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# crossed temperature by genome size, repertoire, oxygen use and habitat contrasts (class A against class B), with the permutation control of analyze_x2.py
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p cross
P=pred/fam_Bacteria/aln; M=ogt:20-40.01; Y=0.5-1.5; N0=0-0.5; PA=Patescibacteriota
# tag | class A | class B | excluded phyla | n
J=(
"tm_all|ogt:60-200|$M||8"
"tm_noPates|ogt:60-200|$M|$PA|8"
"tm_s15_25_n8|ogt:60-200,genome_size:1500000-2500000|$M,genome_size:1500000-2500000||8"
"tm_s15_25_n6|ogt:60-200,genome_size:1500000-2500000|$M,genome_size:1500000-2500000||6"
"tm_s25_35_n8|ogt:60-200,genome_size:2500000-3500000|$M,genome_size:2500000-3500000||8"
"tm_s25_35_n6|ogt:60-200,genome_size:2500000-3500000|$M,genome_size:2500000-3500000||6"
"tm_s35_60_n8|ogt:60-200,genome_size:3500000-6000000|$M,genome_size:3500000-6000000||8"
"tm_s35_60_n6|ogt:60-200,genome_size:3500000-6000000|$M,genome_size:3500000-6000000||6"
"tm_k600_1000_n8|ogt:60-200,n_ko:600-1000|$M,n_ko:600-1000||8"
"tm_k600_1000_n6|ogt:60-200,n_ko:600-1000|$M,n_ko:600-1000||6"
"tm_k1000_1400_n8|ogt:60-200,n_ko:1000-1400|$M,n_ko:1000-1400||8"
"tm_k1000_1400_n6|ogt:60-200,n_ko:1000-1400|$M,n_ko:1000-1400||6"
"tm_anaer_n8|ogt:60-200,p_aerobe:0-0.2|$M,p_aerobe:0-0.2||8"
"tm_anaer_n6|ogt:60-200,p_aerobe:0-0.2|$M,p_aerobe:0-0.2||6"
"tm_aer_n8|ogt:60-200,p_aerobe:0.8-1.01|$M,p_aerobe:0.8-1.01||8"
"tm_aer_n6|ogt:60-200,p_aerobe:0.8-1.01|$M,p_aerobe:0.8-1.01||6"
"tm_free_n8|ogt:60-200,host_any:$N0|$M,host_any:$N0||8"
"tm_free_n6|ogt:60-200,host_any:$N0|$M,host_any:$N0||6"
"tm_repair_n8|ogt:60-200,n_repair:24-99|$M,n_repair:24-99||8"
"tm_repair_n6|ogt:60-200,n_repair:24-99|$M,n_repair:24-99||6"
"size_t45_60_n8|ogt:45-60,genome_size:q0.67-q1|ogt:45-60,genome_size:q0-q0.33||8"
"size_t45_60_n6|ogt:45-60,genome_size:q0.67-q1|ogt:45-60,genome_size:q0-q0.33||6"
"nko_t45_60_n6|ogt:45-60,n_ko:q0.67-q1|ogt:45-60,n_ko:q0-q0.33||6"
"size_t60_n8|ogt:60-200,genome_size:q0.67-q1|ogt:60-200,genome_size:q0-q0.33||8"
"size_t60_n6|ogt:60-200,genome_size:q0.67-q1|ogt:60-200,genome_size:q0-q0.33||6"
"nko_t60_n6|ogt:60-200,n_ko:q0.67-q1|ogt:60-200,n_ko:q0-q0.33||6"
"size_t50_n8|ogt:50-200,genome_size:q0.67-q1|ogt:50-200,genome_size:q0-q0.33||8"
"size_t50_n6|ogt:50-200,genome_size:q0.67-q1|ogt:50-200,genome_size:q0-q0.33||6"
"nko_t50_n6|ogt:50-200,n_ko:q0.67-q1|ogt:50-200,n_ko:q0-q0.33||6"
)
IFS='|' read TAG A B XP N <<< "${J[$SLURM_ARRAY_TASK_ID]}"
o=cross/res_$TAG.tsv; [ -s "$o" ] && exit 0
export EXCL_PHYLA=$XP
python3 $PIPELINE/05_counts/analyze_x2.py $P $o.tmp $N 200 $A $B - cov_life3.tsv && mv $o.tmp $o

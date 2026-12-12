#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_life
#SBATCH --array=0-8
#SBATCH -o logs/life.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# habitat and phenotype contrasts among mesophiles (class A against class B), with the permutation control of analyze_x2.py
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p life
P=pred/fam_Bacteria/aln; M=ogt:20-40.01; Y=0.5-1.5; N0=0-0.5; PA=Patescibacteriota
# tag | class A | class B | excluded phyla | n
J=(
"host_any|$M,host_any:$Y|$M,host_any:$N0||8"
"host_iso|$M,host_iso:$Y|$M,host_iso:$N0||8"
"host_bd|$M,host_bd:$Y|$M,host_bd:$N0||8"
"size_free|$M,host_any:$N0,genome_size:q0.75-q1|$M,host_any:$N0,genome_size:q0-q0.25||8"
"mag|$M,mag:$Y|$M,mag:$N0||8"
"size_isolates|$M,mag:$N0,genome_size:q0.75-q1|$M,mag:$N0,genome_size:q0-q0.25||8"
"aqua_soil|$M,aqua_iso:$Y|$M,soil_iso:$Y||8"
"eng|$M,eng_iso:$Y|$M,eng_iso:$N0||8"
"aerobe_n4|$M,aerobe:$Y|$M,aerobe:$N0||4"
)
IFS='|' read TAG A B XP N <<< "${J[$SLURM_ARRAY_TASK_ID]}"
o=life/res_$TAG.tsv; [ -s "$o" ] && exit 0
export EXCL_PHYLA=$XP
python3 $PIPELINE/05_counts/analyze_x2.py $P $o.tmp $N 200 $A $B - cov_life.tsv && mv $o.tmp $o

#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -J thermo_x2
#SBATCH --array=0-8
#SBATCH -o logs/x2.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# genome size among mesophiles (large against small quarter): composition (permutation), reduced lineages left out, GC held fixed
set -euo pipefail
W=$THERMO_WORK; cd $W; module load python/3.11.4; mkdir -p x2
P=pred/fam_Bacteria/aln; ME=ogt:20-40.01
HOSTO=Mycoplasmatales,Acholeplasmatales,Rickettsiales,Chlamydiales,Holosporales,Entomoplasmatales,Mycoplasmoidales
TAG=(size_hi_lo gc_hi_lo size_noPates size_noPates_noHost size_gc30_45 size_gc45_60 size_gc60_75 dtg_slow_fast size_noPates_gc45_60)
G=("" "" "" "" ,gc_percentage:30-45 ,gc_percentage:45-60 ,gc_percentage:60-75 "" ,gc_percentage:45-60)
V=(genome_size gc_percentage genome_size genome_size genome_size genome_size genome_size dt_grodon genome_size)
XP=("" "" Patescibacteriota Patescibacteriota "" "" "" "" Patescibacteriota); XO=("" "" "" $HOSTO "" "" "" "" "")
i=$SLURM_ARRAY_TASK_ID; o=x2/res_${TAG[$i]}.tsv
[ -s "$o" ] && exit 0
export EXCL_PHYLA=${XP[$i]} EXCL_ORDERS=${XO[$i]}
python3 $PIPELINE/05_counts/analyze_x2.py $P $o.tmp 8 200 $ME${G[$i]},${V[$i]}:q0.75-q1 $ME${G[$i]},${V[$i]}:q0-q0.25 - cov_dt2.tsv && mv $o.tmp $o

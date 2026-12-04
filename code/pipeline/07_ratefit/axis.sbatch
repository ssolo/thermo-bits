#!/bin/bash
#SBATCH -t 2:00:00 -c 2 --mem=6G -o logs/%x_%A_%a.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch -p <partition> --array=0-N -J name axis.sbatch <seed> <cog list> <families per task> [CHRONO|RED] [tm|mm|sf] [slow|mid|fast] [orders per phylum] [lo_hi window of growth temperature] [genome size window] [bank] [lo_hi window of GC content, percent]; resume-safe
set -uo pipefail
D=$THERMO_WORK/ratefit; cd $D
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
module load python/3.11.4 iqtree2/2.3.6
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
SEED=$1; LIST=$2; PER=$3; DES=${4:-CHRONO}; CL=${5:-tm}; [ $DES = RED ] && OUT=out2/axisR_s$SEED || OUT=out2/axis_s$SEED; [ $CL != tm ] && OUT=${OUT}_$CL; ST=${6:-}; case $ST in slow) RR=-9,-0.1;; mid) RR=-0.1,0.15;; fast) RR=0.15,9;; *) RR=;; esac; [ -n "$ST" ] && OUT=${OUT}_r$ST; OP=${7:-}; [ -n "$OP" ] && OUT=${OUT}_o$OP; AL=${9:-}; BK=${10:-}; [ -n "$BK" ] && OUT=${OUT}_b$BK; [ -n "$AL" ] && OUT=${OUT}_a${AL//,/_}; TW=${8:-}; TLO=; THI=; if [ -n "$TW" ]; then TLO=${TW%_*}; THI=${TW#*_}; OUT=${OUT}_t$TW; fi; GC=${11:-}; [ -n "$GC" ] && OUT=${OUT}_gc$GC; mkdir -p $OUT/chunks $OUT/work_$SLURM_ARRAY_TASK_ID
C=$OUT/chunks/c_$SLURM_ARRAY_TASK_ID.txt
awk -v k=$SLURM_ARRAY_TASK_ID -v p=$PER 'NR>k*p && NR<=(k+1)*p' $LIST > $C
[ -s $C ] || exit 0
python3 -u $PIPELINE/07_ratefit/axis.py ../pred/fam_Bacteria/aln $C $OUT/part_$SLURM_ARRAY_TASK_ID.tsv $OUT/work_$SLURM_ARRAY_TASK_ID --seed $SEED --design $DES --classes $CL ${RR:+--rr=$RR} ${OP:+--orders_per $OP} ${TW:+--tlo $TLO --thi $THI} ${AL:+--allow $AL} ${BK:+--bank $BK} ${GC:+--gc ${GC/_/,}} --threads 2 && echo DONE

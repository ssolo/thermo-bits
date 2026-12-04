#!/bin/bash
#SBATCH -t 2:00:00 -c 1 --mem=8G -o logs/%x_%A_%a.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch --array=a-b -J name rf2.sbatch <mode> <outdir> <cog list> <families per task> [rf2 options...]; resume-safe
set -uo pipefail
D=$THERMO_WORK/ratefit; cd $D
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
module load python/3.11.4
MODE=$1; OUT=$2; LIST=$3; PER=$4; shift 4; mkdir -p $OUT/chunks
C=$OUT/chunks/c_$SLURM_ARRAY_TASK_ID.txt
awk -v k=$SLURM_ARRAY_TASK_ID -v p=$PER 'NR>k*p && NR<=(k+1)*p' $LIST > $C
[ -s $C ] || exit 0
python3 -u $PIPELINE/07_ratefit/rf2.py $MODE ../pred/fam_Bacteria/aln $C $OUT/part_$SLURM_ARRAY_TASK_ID.tsv --seed $((SLURM_ARRAY_TASK_ID + 1)) "$@" && echo DONE

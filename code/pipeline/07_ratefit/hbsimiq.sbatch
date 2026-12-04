#!/bin/bash
#SBATCH -t 4:00:00 -c 2 --mem=6G -o logs/%x_%A_%a.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch -p <partition> --array=0-N -J name hbsim.sbatch <eps> <seed> <cog list> <families per task>; resume-safe
set -uo pipefail
D=$THERMO_WORK/ratefit; cd $D
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
module load python/3.11.4 iqtree2/2.3.6
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
EPS=$1; SEED=$2; LIST=$3; PER=$4; OUT=out2/hbsimiq_e${EPS}_s$SEED; mkdir -p $OUT/chunks $OUT/work_$SLURM_ARRAY_TASK_ID
C=$OUT/chunks/c_$SLURM_ARRAY_TASK_ID.txt
awk -v k=$SLURM_ARRAY_TASK_ID -v p=$PER 'NR>k*p && NR<=(k+1)*p' $LIST > $C
[ -s $C ] || exit 0
python3 -u $PIPELINE/07_ratefit/hbsim.py ../pred/fam_Bacteria/aln $C $OUT/part_$SLURM_ARRAY_TASK_ID.tsv --seed $SEED --eps $EPS --iq $OUT/work_$SLURM_ARRAY_TASK_ID && echo DONE

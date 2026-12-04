#!/bin/bash
#SBATCH -t 2:00:00 -c 2 --mem=6G -o logs/%x_%A_%a.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch -p <partition> --array=0-N -J name axis.sbatch <seed> <cog list> <families per task> ; resume-safe
set -uo pipefail
D=$THERMO_WORK/ratefit; cd $D
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
module load python/3.11.4 iqtree2/2.3.6
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
SEED=$1; LIST=$2; PER=$3; OUT=out2/axisG_s$SEED; mkdir -p $OUT/chunks $OUT/work_$SLURM_ARRAY_TASK_ID
C=$OUT/chunks/c_$SLURM_ARRAY_TASK_ID.txt
awk -v k=$SLURM_ARRAY_TASK_ID -v p=$PER 'NR>k*p && NR<=(k+1)*p' $LIST > $C
[ -s $C ] || exit 0
python3 -u $PIPELINE/07_ratefit/geneaxis.py ../pred/fam_Bacteria/aln $C $OUT/part_$SLURM_ARRAY_TASK_ID.tsv $OUT/work_$SLURM_ARRAY_TASK_ID --seed $SEED --threads 2 && echo DONE

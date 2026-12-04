#!/bin/bash
#SBATCH -J tplm_if
#SBATCH -p short-a100
#SBATCH --gres=gpu:1
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 2:00:00
#SBATCH --requeue
#SBATCH --array=0-31
#SBATCH -o logs/if-%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# ESM-IF1 scores of the OmegaFold models of one slice of a set. Resume-safe. ASCII only.
#   sbatch [--array=0-(NT-1)] --export=ALL,NT=32 esmif_score.sbatch <set>
set -u
W=$PLM_WORK; cd "$W" || exit 2
module load python/3.11.11
unset PYTHONPATH; export PYTHONNOUSERSITE=1 TMPDIR=$W/dl/tmp TORCH_HOME=$W/dl/esmif OMP_NUM_THREADS=2
S=sets/${1:-plm}; K=${SLURM_ARRAY_TASK_ID:-0}; NT=${NT:-32}
mkdir -p $S/score_if
[ -s $S/score_if/slice$K.npz ] && { echo SCORE_DONE; exit 0; }
$W/venv_if/bin/python -I $PIPELINE/08_plm_structure/esmif_score.py $S $K $NT $S/score_if/slice$K.npz ${BR:-300000}

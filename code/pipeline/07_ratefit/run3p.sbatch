#!/bin/bash
#SBATCH -c 8 --mem=12G -o logs/%x_%A_%a.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910,deigo011019
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch -p <partition> -t <time> -c <W> --mem=<mem> --array=<tasks> -J <name> [--export=ALL,CHUNKS=<M>] \
#          run3p.sbatch <axis|jack> <2|3> <out dir> <cog list> <families per chunk> <options ...>
#   as run3.sbatch (same chunks, part files and options), but task K runs the M chunks M*K to M*K+M-1, W of them side by
#   side (W = cpus per task, M = CHUNKS, W unless set), to stay below the limit on submitted jobs (2016 on compute).
#   DRY=1 prints the commands instead of running them. Resume-safe; an out dir keeps one chunk size. ASCII only.
set -uo pipefail
D=${RATEFIT_DIR:-$THERMO_WORK/ratefit}; cd $D || exit 1
if [ "${DRY:-0}" != 1 ]; then if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi; fi
WHAT=$1; V=$2; OUT=$3; LIST=$4; PER=$5; shift 5
case $V in 2) MODS="python/3.11.4 iqtree2/2.3.6"; IQ=iqtree2;; 3) MODS="python/3.11.4 iqtree3/3.0.1"; IQ=iqtree3;; *) echo "IQ-TREE version: 2 or 3"; exit 2;; esac
case $WHAT in axis|jack) ;; *) echo "axis or jack"; exit 2;; esac
if [ "${DRY:-0}" != 1 ]; then module load $MODS; $IQ --version | head -1; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 WHAT OUT LIST PER IQ DRY=${DRY:-0}
W=${SLURM_CPUS_PER_TASK:-8}; M=${CHUNKS:-$W}; K=$SLURM_ARRAY_TASK_ID; mkdir -p $OUT/chunks
one() {          # one <chunk number> <options ...>
  local k=$1; shift; local C=$OUT/chunks/c_$k.txt run=""
  awk -v k=$k -v p=$PER 'NR>k*p && NR<=(k+1)*p' $LIST > $C
  [ -s $C ] || return 0
  [ $DRY = 1 ] && run=echo
  if [ $WHAT = axis ]; then
    $run python3 -u $PIPELINE/07_ratefit/axis.py ../pred/fam_Bacteria/aln $C $OUT/part_$k.tsv $OUT/work_$k --design RED --classes tm --lean --threads 1 --iqtree $IQ "$@"
  else
    $run python3 -u $PIPELINE/07_ratefit/jack_win.py ../pred/fam_Bacteria/aln $C $OUT/part_$k.tsv $OUT/work_$k --threads 1 --iqtree $IQ "$@"
  fi
  local rc=$?; rmdir $OUT/work_$k 2>/dev/null; return $rc
}
export -f one
seq $((K * M)) $((K * M + M - 1)) | xargs -P $W -I{} bash -c 'one "$0" "$@"' {} "$@"
rc=$?; [ $rc = 0 ] && echo DONE; exit $rc

#!/bin/bash
#SBATCH -c 1 --mem=2G -o logs/%x_%A_%a.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910,deigo011019
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# usage: sbatch -p <partition> -t <time> --array=<tasks> -J <name> run3.sbatch <axis|jack> <2|3> <out dir> <cog list> <families per task> <options ...>
#   axis: axis.py --design RED --classes tm --lean (counts, rate per class on RED, free branch lengths); jack: jack_win.py
#   <2|3>: IQ-TREE 2.3.6 (module iqtree2/2.3.6) or IQ-TREE 3.0.1 (module iqtree3/3.0.1); the options go to the script
#   resume-safe: both scripts skip the families that are already in the part file. ASCII only.
set -uo pipefail
D=$THERMO_WORK/ratefit; cd $D
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
WHAT=$1; V=$2; OUT=$3; LIST=$4; PER=$5; shift 5
case $V in
  2) module load python/3.11.4 iqtree2/2.3.6; IQ=iqtree2;;
  3) module load python/3.11.4 iqtree3/3.0.1; IQ=iqtree3;;
  *) echo "IQ-TREE version: 2 or 3"; exit 2;;
esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
$IQ --version | head -1
k=$SLURM_ARRAY_TASK_ID; mkdir -p $OUT/chunks; C=$OUT/chunks/c_$k.txt
awk -v k=$k -v p=$PER 'NR>k*p && NR<=(k+1)*p' $LIST > $C
[ -s $C ] || exit 0
case $WHAT in
  axis) python3 -u $PIPELINE/07_ratefit/axis.py ../pred/fam_Bacteria/aln $C $OUT/part_$k.tsv $OUT/work_$k --design RED --classes tm --lean --threads 1 --iqtree $IQ "$@";;
  jack) python3 -u $PIPELINE/07_ratefit/jack_win.py ../pred/fam_Bacteria/aln $C $OUT/part_$k.tsv $OUT/work_$k --threads 1 --iqtree $IQ "$@";;
  *) echo "axis or jack"; exit 2;;
esac
rc=$?; rmdir $OUT/work_$k 2>/dev/null; [ $rc = 0 ] && echo DONE; exit $rc

#!/bin/bash
#SBATCH -J tplm_score
#SBATCH -p short-a100
#SBATCH --gres=gpu:1
#SBATCH -c 6
#SBATCH --mem=32G
#SBATCH -t 2:00:00
#SBATCH --requeue
#SBATCH --array=0-31
#SBATCH -o logs/score-%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# ProSST structure tokens of the OmegaFold models of one slice, then ProSST log-probabilities. Resume-safe. ASCII only.
#   sbatch tokscore.sbatch <set>
set -u
W=$PLM_WORK; T=$AFDB_TOK; cd "$W" || exit 2
module load python/3.11.11
unset PYTHONPATH; export PYTHONNOUSERSITE=1 TMPDIR=$W/dl/tmp OMP_NUM_THREADS=1
S=sets/${1:-plm}; K=${SLURM_ARRAY_TASK_ID:-0}; NT=${NT:-32}; PY=$W/venv/bin/python
mkdir -p $S/tok $S/score $S/tmp
[ -s $S/score/slice$K.npz ] && { echo SCORE_DONE; exit 0; }
if [ ! -s $S/tok/slice$K.npz ]; then
  $PY -I - $S $K $NT <<'PY'
import sys, os, io, gzip, tarfile
S, K, NT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rec = [l.strip() for l in open(S + '/seqs.fa')]
rec = sorted(zip(rec[0::2], rec[1::2]), key=lambda r: (len(r[1]), r[0]))[K::NT]
n = 0
with tarfile.open('%s/tmp/slice%d.tar' % (S, K), 'w') as tf:
    for h, s in rec:
        f = '%s/pdb/%s.pdb' % (S, h[1:])
        if not os.path.exists(f): continue
        b = gzip.compress(open(f, 'rb').read()); ti = tarfile.TarInfo(h[1:] + '.pdb.gz'); ti.size = len(b); tf.addfile(ti, io.BytesIO(b)); n += 1
print('slice', K, 'models', n, 'of', len(rec), flush=True)
PY
  echo $W/$S/tmp/slice$K.tar > $S/tmp/slice$K.list
  $PY -I $T/code/prosst_fast.py --prosst $T/P --centers $T/2048.npy --tars $S/tmp/slice$K.list --out $S/tok --workers 4 || exit 5
fi
$PY -I $PIPELINE/08_plm_structure/prosst_score.py $W/dl/prosst $S/tok/slice$K.npz $S/score/slice$K.npz

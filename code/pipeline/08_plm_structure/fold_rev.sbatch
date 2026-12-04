#!/bin/bash
#SBATCH -J tplm_foldr
#SBATCH -p gpu-v100
#SBATCH --gres=gpu:v100:1
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 6:00:00
#SBATCH --requeue
#SBATCH --array=0-31
#SBATCH -o logs/foldr-%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# Second worker for fold.sbatch: takes the same slice from the long end, 25 sequences at a time, skipping every sequence
# that already has a PDB, so it meets the forward worker in the middle. ASCII only.   sbatch fold_rev.sbatch <set>
set -u
W=$PLM_WORK; cd "$W" || exit 2
module load python/3.11.11
unset PYTHONPATH; export PYTHONNOUSERSITE=1 TMPDIR=$W/dl/tmp
S=sets/${1:-plm}; K=${SLURM_ARRAY_TASK_ID:-0}; NT=${NT:-32}
mkdir -p $S/pdb $S/tmp
while true; do
$W/venv/bin/python -I - $S $K $NT <<'PY'
import sys, os
S, K, NT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rec = [l.strip() for l in open(S + '/seqs.fa')]
rec = sorted(zip(rec[0::2], rec[1::2]), key=lambda r: (len(r[1]), r[0]))[K::NT]
todo = [r for r in rec if not os.path.exists('%s/pdb/%s.pdb' % (S, r[0][1:]))][-25:]
open('%s/tmp/rslice%d.fa' % (S, K), 'w').write(''.join('%s\n%s\n' % r for r in todo))
print('slice', K, 'batch', len(todo), flush=True)
PY
[ -s $S/tmp/rslice$K.fa ] || break
(cd dl/omegafold/OmegaFold && $W/venv/bin/python main.py $W/$S/tmp/rslice$K.fa $W/$S/pdb --weights_file $W/weights/omegafold_release1.pt --model 1 2>&1 | grep -vE "^INFO:root:(Predicting|Saving)" | tail -3)
done
echo FOLD_DONE

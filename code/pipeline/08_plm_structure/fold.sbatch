#!/bin/bash
#SBATCH -J tplm_fold
#SBATCH -p short-a100
#SBATCH --gres=gpu:1
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 2:00:00
#SBATCH --requeue
#SBATCH --array=0-31
#SBATCH -o logs/fold-%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# OmegaFold (model 1, default cycles) on one of 32 slices of a FASTA. Resume-safe: sequences with a PDB are skipped.
#   sbatch fold.sbatch <set>     (reads sets/<set>/seqs.fa, writes sets/<set>/pdb/<id>.pdb). ASCII only.
set -u
W=$PLM_WORK; cd "$W" || exit 2
module load python/3.11.11
unset PYTHONPATH; export PYTHONNOUSERSITE=1 TMPDIR=$W/dl/tmp
S=sets/${1:-plm}; K=${SLURM_ARRAY_TASK_ID:-0}; NT=${NT:-32}
mkdir -p $S/pdb $S/tmp
$W/venv/bin/python -I - $S $K $NT <<'PY'
import sys, os
S, K, NT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rec = [l.strip() for l in open(S + '/seqs.fa')]
rec = sorted(zip(rec[0::2], rec[1::2]), key=lambda r: (len(r[1]), r[0]))[K::NT]
todo = [r for r in rec if not os.path.exists('%s/pdb/%s.pdb' % (S, r[0][1:]))]
open('%s/tmp/slice%d.fa' % (S, K), 'w').write(''.join('%s\n%s\n' % r for r in todo))
print('slice', K, 'sequences', len(rec), 'to do', len(todo), flush=True)
PY
[ -s $S/tmp/slice$K.fa ] || { echo FOLD_DONE; exit 0; }
cd dl/omegafold/OmegaFold && $W/venv/bin/python main.py $W/$S/tmp/slice$K.fa $W/$S/pdb --weights_file $W/weights/omegafold_release1.pt --model 1 2>&1 | grep -vE "^INFO:root:(Predicting|Saving)" | tail -20
echo FOLD_DONE

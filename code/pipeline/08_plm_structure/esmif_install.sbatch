#!/bin/bash
#SBATCH -J tplm_ifinst
#SBATCH -p short-a100
#SBATCH --gres=gpu:1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 1:00:00
#SBATCH -o logs/ifinstall-%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# Second structure-conditioned model for the stability estimate: ESM-IF1 (fair-esm) in its own venv, weights by curl.
# Resume-safe. ASCII only.
set -u
W=$PLM_WORK
cd "$W" || exit 2
module load python/3.11.11
unset PYTHONPATH
export PYTHONNOUSERSITE=1 PIP_CACHE_DIR=$W/dl/pipcache TMPDIR=$W/dl/tmp TORCH_HOME=$W/dl/esmif
mkdir -p $TMPDIR $TORCH_HOME/hub/checkpoints
[ -x venv_if/bin/python ] || python3.11 -m venv venv_if
PY=$W/venv_if/bin/python
$PY -c "import sys; assert sys.prefix != sys.base_prefix; print(sys.prefix)" || exit 4
$PY -m pip install --upgrade pip 2>&1 | tail -1
$PY -m pip install "torch==2.6.0" "numpy<2.3" fair-esm torch_geometric biotite scipy > logs/pip_if.log 2>&1; echo PIP_EXIT=$?
$PY -m pip install torch_scatter -f https://data.pyg.org/whl/torch-2.6.0+cu124.html >> logs/pip_if.log 2>&1; echo PIP_SCATTER_EXIT=$?
F=$TORCH_HOME/hub/checkpoints/esm_if1_gvp4_t16_142M_UR50.pt
[ -s $F ] || { curl -sL --retry 3 -o $F.tmp https://dl.fbaipublicfiles.com/fair-esm/models/esm_if1_gvp4_t16_142M_UR50.pt && mv $F.tmp $F; }
ls -la $TORCH_HOME/hub/checkpoints
$PY -m pip list 2>/dev/null | grep -iE "^torch|esm|biotite|numpy|scipy"
$PY -I - <<'PY'
import argparse, torch
torch.serialization.add_safe_globals([argparse.Namespace])
print("torch", torch.__version__, torch.cuda.is_available(), torch.cuda.get_device_name(0))
import esm, esm.inverse_folding, inspect
print("esm", esm.__version__, inspect.getsourcefile(esm.inverse_folding))
model, alphabet = esm.pretrained.esm_if1_gvp4_t16_142M_UR50()
print("loaded", sum(p.numel() for p in model.parameters()), "parameters; alphabet", len(alphabet.all_toks), alphabet.all_toks[:30])
PY
echo INSTALL_DONE

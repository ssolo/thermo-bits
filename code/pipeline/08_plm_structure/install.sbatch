#!/bin/bash
#SBATCH -J tplm_inst
#SBATCH -p short-a100
#SBATCH --gres=gpu:1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 1:00:00
#SBATCH -o logs/install-%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# Environment for the language model study: own venv, OmegaFold checkout and weights, ProSST-2048 files. Resume-safe. ASCII only.
set -u
W=$PLM_WORK
cd "$W" || exit 2
module load python/3.11.11
unset PYTHONPATH
export PYTHONNOUSERSITE=1 PIP_CACHE_DIR=$W/dl/pipcache TMPDIR=$W/dl/tmp
mkdir -p $TMPDIR dl/omegafold dl/prosst weights
[ -x venv/bin/python ] || python3.11 -m venv venv
PY=$W/venv/bin/python
$PY -c "import sys; assert sys.prefix != sys.base_prefix; print(sys.prefix)" || exit 4
$PY -m pip install --upgrade pip 2>&1 | tail -1
$PY -m pip install "torch==2.6.0" "transformers==4.48.1" safetensors biopython numpy > logs/pip.log 2>&1; echo PIP_EXIT=$?
[ -d dl/omegafold/OmegaFold ] || git clone --depth 1 https://github.com/HeliXonProtein/OmegaFold dl/omegafold/OmegaFold
[ -s weights/omegafold_release1.pt ] || { curl -sL --retry 3 -o weights/of.tmp https://helixon.s3.amazonaws.com/release1.pt && mv weights/of.tmp weights/omegafold_release1.pt; }
for f in config.json configuration_prosst.py modeling_prosst.py special_tokens_map.json tokenizer_config.json vocab.txt model.safetensors; do
  [ -s dl/prosst/$f ] || { curl -sL --retry 3 -o dl/prosst/$f.tmp https://huggingface.co/AI4Protein/ProSST-2048/resolve/main/$f && mv dl/prosst/$f.tmp dl/prosst/$f; }
done
ls -la weights dl/prosst
(cd dl/omegafold/OmegaFold && git log --oneline -1)
$PY -I - <<PY
import torch
print("torch", torch.__version__, torch.cuda.is_available(), torch.cuda.get_device_name(0))
import transformers, Bio, safetensors; print("transformers", transformers.__version__)
PY
echo INSTALL_DONE

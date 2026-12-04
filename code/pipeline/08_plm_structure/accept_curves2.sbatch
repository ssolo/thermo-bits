#!/bin/bash
#SBATCH -p compute -t 12:00:00 -c 1 --mem=24G -o logs/%x_%j.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -uo pipefail
D=$THERMO_WORK/plm_tilt; cd $D
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
module load python/3.11.4
python3 -u $PIPELINE/08_plm_structure/accept_curves2.py $PLM_SETS/plm accept_curves2.npz && echo DONE

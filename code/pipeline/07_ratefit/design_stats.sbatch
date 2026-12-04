#!/bin/bash
#SBATCH -p short -t 1:30:00 -c 1 --mem=6G -o logs/%x_%j.txt
#SBATCH --exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -uo pipefail
D=$THERMO_WORK/ratefit; cd $D
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
module load python/3.11.4
python3 -u $PIPELINE/07_ratefit/design_stats.py out2/$1 $2 out2/design_$1.tsv && echo DONE

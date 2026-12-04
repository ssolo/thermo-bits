#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# One file per run directory of out3 (header once) in out3/cat. Reads the part files only, deletes nothing. ASCII only.
cd $THERMO_WORK/ratefit/out3 || exit 1
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
mkdir -p cat
for d in */; do d=${d%/}; [ "$d" = cat ] && continue; ls $d/part_*.tsv > /dev/null 2>&1 || continue
  awk 'FNR==1 && NR!=1 {next} {print}' $d/part_*.tsv > cat/$d.tsv; done
ls cat | wc -l; cat cat/*.tsv | wc -l

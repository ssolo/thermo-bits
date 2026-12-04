#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# symmetric mesophile controls and leave-one-phylum-out runs of ratefit v2
set -u
cd $THERMO_WORK/ratefit
run() { local name=$1 part=$2 out=$3; shift 3
  local n=$(( ($(wc -l < cogs_all.txt) + 3) / 4 - 1 ))
  sbatch --parsable -p $part --array=0-$n -J $name $PIPELINE/07_ratefit/rf2.sbatch fit $out cogs_all.txt 4 "$@"; }
echo ctrl_red   $(run f_ctlR short   out2/fit_LG_RED_mm_sym    --exch LG --time RED --classes mm)
echo ctrl_chr   $(run f_ctlC compute out2/fit_LG_CHRONO_mm_sym --exch LG --time CHRONO --classes mm)
i=0
for ph in Chloroflexota Bacillota Hydrothermota Desulfobacterota Patescibacteriota; do
  if [ $((i % 2)) -eq 0 ]; then p1=short; p2=compute; else p1=compute; p2=short; fi
  echo no_$ph $(run f_nR$i $p1 out2/fit_LG_RED_tm_no$ph --exch LG --time RED --classes tm --exclude $ph) $(run f_nC$i $p2 out2/fit_LG_CHRONO_tm_no$ph --exch LG --time CHRONO --classes tm --exclude $ph)
  i=$((i + 1))
done

#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# further independent draws of genomes for the main fits and the symmetric controls (average over draws per family)
set -u
cd $THERMO_WORK/ratefit
run() { local name=$1 part=$2 out=$3; shift 3
  local n=$(( ($(wc -l < cogs_all.txt) + 3) / 4 - 1 ))
  sbatch --parsable -p $part --array=0-$n -J $name $PIPELINE/07_ratefit/rf2.sbatch fit $out cogs_all.txt 4 "$@"; }
for s in 2001 3001 4001; do
  echo red_$s $(run f_R$s short   out2/fit_LG_RED_tm_seed$s    --exch LG --time RED --classes tm --seed $s)
  echo chr_$s $(run f_C$s compute out2/fit_LG_CHRONO_tm_seed$s --exch LG --time CHRONO --classes tm --seed $s)
done
for s in 5001 6001; do
  echo cred_$s $(run f_cR$s short   out2/fit_LG_RED_mm_sym_seed$s    --exch LG --time RED --classes mm --seed $s)
  echo cchr_$s $(run f_cC$s compute out2/fit_LG_CHRONO_mm_sym_seed$s --exch LG --time CHRONO --classes mm --seed $s)
done

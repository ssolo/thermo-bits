#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# stationary information against growth temperature (thermophile windows 50-60, 60-70, >= 70 C), the main contrast
# again with the class weights written, and slow against fast mesophiles as a positive control of the rate
# separation; two draws each, RED design; one test family first, arrays held on it
set -u
cd $THERMO_WORK/ratefit
T1=$(sbatch --parsable -p short --array=0 -J f8_test $PIPELINE/07_ratefit/rf2.sbatch fit out2/test8_sf cogs_axistest.txt 1 --exch LG --time RED --classes sf --savew --ratefile rate_cov.tsv)
T2=$(sbatch --parsable -p short --array=0 -J f8_test $PIPELINE/07_ratefit/rf2.sbatch fit out2/test8_bin cogs_axistest.txt 1 --exch LG --time RED --classes tm --tlo 50 --thi 60 --savew)
echo tests $T1 $T2
n=$(( ($(wc -l < cogs_all.txt) + 3) / 4 - 1 )); dep=afterok:$T1:$T2
run() { local name=$1 part=$2 out=$3; shift 3; sbatch --parsable -p $part --dependency=$dep --array=0-$n -J $name $PIPELINE/07_ratefit/rf2.sbatch fit $out cogs_all.txt 4 "$@"; }
for s in 21001 22001; do
  echo b50_$s $(run f_b50_$s short   out2/fit_LG_RED_t50_60_s$s  --exch LG --time RED --classes tm --tlo 50 --thi 60 --savew --seed $s)
  echo b60_$s $(run f_b60_$s compute out2/fit_LG_RED_t60_70_s$s  --exch LG --time RED --classes tm --tlo 60 --thi 70 --savew --seed $s)
  echo b70_$s $(run f_b70_$s short   out2/fit_LG_RED_t70_s$s     --exch LG --time RED --classes tm --tlo 70 --savew --seed $s)
done
for s in 23001 24001; do echo tmw_$s $(run f_tmw_$s compute out2/fit_LG_RED_tm_w_s$s --exch LG --time RED --classes tm --savew --seed $s); done
for s in 25001 26001; do echo sf_$s $(run f_sf_$s short out2/fit_LG_RED_sf_s$s --exch LG --time RED --classes sf --savew --ratefile rate_cov.tsv --seed $s); done

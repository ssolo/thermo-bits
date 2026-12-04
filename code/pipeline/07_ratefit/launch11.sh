#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# thermophiles against mesophiles drawn from the same band of GC content of the genome (below 45, 45 to 55, 55 and
# above percent), RED design with four orders per phylum as in the rate bands, two draws each; one test task first
set -u
cd $THERMO_WORK/ratefit
T=$(sbatch --parsable -p short --array=0 -J gc_test $PIPELINE/07_ratefit/axis.sbatch 2 cogs_axistest.txt 1 RED tm "" 4 "" "" "" 45_55); echo test $T
n=$(( ($(wc -l < cogs_all.txt) + 1) / 2 - 1 ))
for b in 0_45 45_55 55_100; do
  echo ${b}_s61001 $(sbatch --parsable -p short   -t 2:00:00 --dependency=afterok:$T --array=0-$n -J gc${b}_61 $PIPELINE/07_ratefit/axis.sbatch 61001 cogs_all.txt 2 RED tm "" 4 "" "" "" $b)
  echo ${b}_s62001 $(sbatch --parsable -p compute -t 8:00:00 --dependency=afterok:$T --array=0-$n -J gc${b}_62 $PIPELINE/07_ratefit/axis.sbatch 62001 cogs_all.txt 2 RED tm "" 4 "" "" "" $b)
done

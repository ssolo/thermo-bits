#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# time axis test: one test family first, then three draws of all families on identical samples for every axis
# (arrays held until the test job ends well)
set -u
cd $THERMO_WORK/ratefit
echo COG0011 > cogs_axistest.txt
T=$(sbatch --parsable -p short --array=0 -J ax_test $PIPELINE/07_ratefit/axis.sbatch 1 cogs_axistest.txt 1); echo test $T
n=$(( ($(wc -l < cogs_all.txt) + 1) / 2 - 1 ))
echo s7001 $(sbatch --parsable -p short   -t 2:00:00 --dependency=afterok:$T --array=0-$n -J ax_7001 $PIPELINE/07_ratefit/axis.sbatch 7001 cogs_all.txt 2)
echo s8001 $(sbatch --parsable -p compute -t 8:00:00 --dependency=afterok:$T --array=0-$n -J ax_8001 $PIPELINE/07_ratefit/axis.sbatch 8001 cogs_all.txt 2)
echo s9001 $(sbatch --parsable -p short   -t 2:00:00 --dependency=afterok:$T --array=0-$n -J ax_9001 $PIPELINE/07_ratefit/axis.sbatch 9001 cogs_all.txt 2)

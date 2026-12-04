#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# the main RED design through the same fits (rf2 on RED and bac120 trees, IQ-TREE RED scaled and free branch lengths):
# one test family first, three draws held on it
set -u
cd $THERMO_WORK/ratefit
T=$(sbatch --parsable -p short --array=0 -J axR_test $PIPELINE/07_ratefit/axis.sbatch 2 cogs_axistest.txt 1 RED); echo test $T
n=$(( ($(wc -l < cogs_all.txt) + 1) / 2 - 1 ))
echo s7101 $(sbatch --parsable -p compute -t 8:00:00 --dependency=afterok:$T --array=0-$n -J axR_7101 $PIPELINE/07_ratefit/axis.sbatch 7101 cogs_all.txt 2 RED)
echo s8101 $(sbatch --parsable -p short   -t 2:00:00 --dependency=afterok:$T --array=0-$n -J axR_8101 $PIPELINE/07_ratefit/axis.sbatch 8101 cogs_all.txt 2 RED)
echo s9101 $(sbatch --parsable -p compute -t 8:00:00 --dependency=afterok:$T --array=0-$n -J axR_9101 $PIPELINE/07_ratefit/axis.sbatch 9101 cogs_all.txt 2 RED)

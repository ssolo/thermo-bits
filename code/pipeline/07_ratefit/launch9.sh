#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# mutation-selection (Halpern-Bruno) simulations refitted with rf2: the 150 families of cogs_sim3/cogs_sim lists
# (first 150 of cogs_all if absent), tilt eps 0.04 and 0.15; one test family first
set -u
cd $THERMO_WORK/ratefit
head -150 cogs_all.txt > cogs_hb.txt
T=$(sbatch --parsable -p short -t 1:00:00 --array=0 -J hb_test $PIPELINE/07_ratefit/hbsim.sbatch 0.04 1 cogs_axistest.txt 1); echo test $T
n=$(( ($(wc -l < cogs_hb.txt) + 1) / 2 - 1 ))
echo e04 $(sbatch --parsable -p compute --dependency=afterok:$T --array=0-$n -J hb_e04 $PIPELINE/07_ratefit/hbsim.sbatch 0.04 31001 cogs_hb.txt 2)
echo e15 $(sbatch --parsable -p compute --dependency=afterok:$T --array=0-$n -J hb_e15 $PIPELINE/07_ratefit/hbsim.sbatch 0.15 32001 cogs_hb.txt 2)

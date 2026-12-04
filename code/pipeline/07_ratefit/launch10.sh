#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# phylogenetics checks: species tree against gene trees on the main-design samples (same seeds as axisR), a gamma
# shape per class, and a bridging design (one genome per order, up to four orders per phylum, RED tree); tests first
set -u
cd $THERMO_WORK/ratefit
T1=$(sbatch --parsable -p short --array=0 -J g10_test $PIPELINE/07_ratefit/geneaxis.sbatch 2 cogs_axistest.txt 1)
T2=$(sbatch --parsable -p short --array=0 -J g10_test $PIPELINE/07_ratefit/rf2.sbatch fit out2/test10_a2 cogs_axistest.txt 1 --exch LG --time RED --classes tm --alpha2 --savew)
T3=$(sbatch --parsable -p short --array=0 -J g10_test $PIPELINE/07_ratefit/rf2.sbatch fit out2/test10_br cogs_axistest.txt 1 --exch LG --time RED --classes tm --orders_per 4 --genera_per 1 --savew)
echo tests $T1 $T2 $T3
n2=$(( ($(wc -l < cogs_all.txt) + 1) / 2 - 1 )); n4=$(( ($(wc -l < cogs_all.txt) + 3) / 4 - 1 ))
for s in 7101 8101; do echo gene_$s $(sbatch --parsable -p compute -t 8:00:00 --dependency=afterok:$T1 --array=0-$n2 -J axG_$s $PIPELINE/07_ratefit/geneaxis.sbatch $s cogs_all.txt 2); done
for s in 27001 28001; do echo a2_$s $(sbatch --parsable -p short --dependency=afterok:$T2 --array=0-$n4 -J f_a2_$s $PIPELINE/07_ratefit/rf2.sbatch fit out2/fit_LG_RED_tm_a2_s$s cogs_all.txt 4 --exch LG --time RED --classes tm --alpha2 --savew --seed $s); done
for s in 29001 30001; do echo br_$s $(sbatch --parsable -p compute --dependency=afterok:$T3 --array=0-$n4 -J f_br_$s $PIPELINE/07_ratefit/rf2.sbatch fit out2/fit_LG_RED_tm_o4g1_s$s cogs_all.txt 4 --exch LG --time RED --classes tm --orders_per 4 --genera_per 1 --savew --seed $s); done

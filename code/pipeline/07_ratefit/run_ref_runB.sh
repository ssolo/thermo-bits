#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# reference for the GC bands (run_gc_runB.sh): the same draws without a band. usage: run_ref_runB.sh <seed> <chunk>
set -u
cd "$THERMO_WORK/ratefit"; s=$1; k=$2; O=out2_runB/axisR_s${s}_o4_gcall; mkdir -p $O/chunks
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
awk -v k=$k 'NR % 44 == k' cogs_all.txt > $O/chunks/c_$k.txt
/usr/bin/python3 -u $PIPELINE/07_ratefit/axis.py ../pred/fam_Bacteria/aln $O/chunks/c_$k.txt $O/part_$k.tsv $O/work_$k --seed $s --design RED --classes tm --orders_per 4 --threads 1 --lean >> $O/chunks/log_$k.txt 2>&1

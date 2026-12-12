#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# thermophiles against mesophiles within bands of GC content (launch11.sh), run without a scheduler: one task = one band, seed
# and chunk of families. usage: run_gc_runB.sh <band lo_hi> <seed> <chunk>; resume safe (axis.py skips finished families).
# IQ-TREE 3.0.1 stands in for iqtree2 (a link named iqtree2 has to be on the PATH).
set -u
cd "$THERMO_WORK/ratefit"; b=$1; s=$2; k=$3; O=out2_runB/axisR_s${s}_o4_gc$b; mkdir -p $O/chunks
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
awk -v k=$k 'NR % 44 == k' cogs_all.txt > $O/chunks/c_$k.txt
/usr/bin/python3 -u $PIPELINE/07_ratefit/axis.py ../pred/fam_Bacteria/aln $O/chunks/c_$k.txt $O/part_$k.tsv $O/work_$k --seed $s --design RED --classes tm --orders_per 4 --gc ${b/_/,} --threads 1 --lean >> $O/chunks/log_$k.txt 2>&1

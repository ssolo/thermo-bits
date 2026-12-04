#!/bin/bash
#SBATCH -t 2:00:00
#SBATCH -c 1
#SBATCH --mem=12G
#SBATCH -J thermo_x
#SBATCH --array=0-13
#SBATCH -o logs/x.%A_%a.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# divergence time matched temperature runs (0-3) and other covariates among mesophiles (4-13)
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p x
P=pred/fam_Bacteria/aln; Mz=fam_Bacteria/aln; ME=ogt:20-40.01
TAG=(tm_pred_hot60_n8 tm_pred_hot60_n16 tm_meas_hot60_n8 tm_pred_warm50_n8 gc_hi_lo gc_hi_lo_tm size_hi_lo size_hi_lo_tm coding_hi_lo trna_hi_lo trna_hi_lo_tm prot_hi_lo gc_mid_lo ssu_hi_lo)
ALN=($P $P $Mz $P $P $P $P $P $P $P $P $P $P $P)
NN=(8 16 8 8 8 8 8 8 8 8 8 8 8 8)
A=(ogt:60-200 ogt:60-200 ogt:60-200 ogt:50-60 $ME,gc_percentage:q0.75-q1 $ME,gc_percentage:q0.75-q1 $ME,genome_size:q0.75-q1 $ME,genome_size:q0.75-q1 $ME,coding_density:q0.75-q1 $ME,trna_count:q0.75-q1 $ME,trna_count:q0.75-q1 $ME,protein_count:q0.75-q1 $ME,gc_percentage:q0.375-q0.625 $ME,ssu_count:q0.75-q1)
B=($ME $ME $ME $ME $ME,gc_percentage:q0-q0.25 $ME,gc_percentage:q0-q0.25 $ME,genome_size:q0-q0.25 $ME,genome_size:q0-q0.25 $ME,coding_density:q0-q0.25 $ME,trna_count:q0-q0.25 $ME,trna_count:q0-q0.25 $ME,protein_count:q0-q0.25 $ME,gc_percentage:q0-q0.25 $ME,ssu_count:q0-q0.25)
T=(chains.tsv chains.tsv chains.tsv chains.tsv - chains.tsv - chains.tsv - - chains.tsv - - -)
i=$SLURM_ARRAY_TASK_ID
o=x/res_${TAG[$i]}.tsv
[ -s "$o" ] && exit 0
python3 $PIPELINE/05_counts/analyze_x.py ${ALN[$i]} $o.tmp ${NN[$i]} 200 ${A[$i]} ${B[$i]} ${T[$i]} cov.tsv && mv $o.tmp $o

#!/bin/bash
#SBATCH -p short
#SBATCH -t 1:00:00
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -J thermo_prep
#SBATCH -o logs/prep.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
W=$THERMO_WORK; cd $W
cat pred/acc.tsv <(cut -f1 genomes.tsv) | sort -u > tmp/allacc.txt
python3 $PIPELINE/06_covariates/tree_red.py $GTDB_BAC120_TREE tmp/allacc.txt chains.tsv
zcat $GTDB_META | awk -F'\t' 'NR==FNR{w[$1]=1;next} FNR==1{for(i=1;i<=NF;i++)c[$i]=i; print "acc\tgc_percentage\tgenome_size\tcoding_density\ttrna_count\tssu_count\tprotein_count"; next} ($1 in w){print $1"\t"$c["gc_percentage"]"\t"$c["genome_size"]"\t"$c["coding_density"]"\t"$c["trna_count"]"\t"$c["ssu_count"]"\t"$c["protein_count"]}' tmp/allacc.txt - > cov.tsv
wc -l chains.tsv cov.tsv; head -3 cov.tsv

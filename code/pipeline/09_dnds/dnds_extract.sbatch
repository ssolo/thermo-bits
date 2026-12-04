#!/bin/bash
#SBATCH --job-name=thermo_dnds_x
#SBATCH --partition=short
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --array=0-399
#SBATCH --requeue
#SBATCH --output=logs/dndsx_%a.out
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# coding DNA of the single-copy KO genes of our genomes and of their nearest neighbours, one parquet per database part
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p dnds/ext logs
D=$DUCKDB; P=$GTDB_PROTEOME_PARQUET
k=$(printf "%04d" $SLURM_ARRAY_TASK_ID); o=dnds/ext/part_$k.parquet; [ -s "$o" ] && exit 0
$D -c "set threads=2; set memory_limit='9GB'; copy (select acc, kegg_ko, dna_seq from (select p.acc, p.kegg_ko, d.dna_seq, count(*) over (partition by p.acc, p.kegg_ko) c from read_parquet('$P/protein_v4/part_$k.parquet') p join read_parquet('$P/protein_dna/part_$k.parquet') d using (protein_id, acc, prot_idx) where p.kegg_ko is not null and p.acc in (select acc from read_csv('dnds/genomes.txt', header=false, columns={'acc':'varchar'}))) where c = 1 order by acc, kegg_ko) to '$o.tmp' (format parquet, compression zstd)"
mv $o.tmp $o; echo done $k

#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -J thermo_ko
#SBATCH -o logs/ko.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# KEGG orthologue repertoire (distinct KO per genome, with copy number) of every genome in the covariate table
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p ko tmp
[ -s ko/genome_ko.parquet ] && exit 0
DB=$DUCKDB
P=$GTDB_PROTEOME_PARQUET
$DB <<SQL
set threads=32; set memory_limit='56GB'; set temp_directory='$W/tmp';
create table g as select acc from read_csv('$W/cov_dt2.tsv', delim='\t', header=true, all_varchar=true);
copy (select p.acc, p.kegg_ko as ko, count(*) as n from read_parquet('$P/protein_v4/*.parquet') p
      where p.acc in (select acc from g) and p.kegg_ko is not null group by 1, 2) to '$W/ko/genome_ko.tmp.parquet' (format parquet);
copy (select p.acc, count(*) as proteins, count(p.kegg_ko) as with_ko, sum(case when p.partial then 1 else 0 end) as partial
      from read_parquet('$P/protein_v4/*.parquet') p where p.acc in (select acc from g) group by 1) to '$W/ko/genome_counts.tsv' (delimiter '\t', header true);
copy (select acc, phylum, class, "order", family, genus, species, ncbi_organism_name, gtdb_representative, contig_count, n50_contigs, completeness, contamination
      from read_parquet('$P/genome.parquet') where acc in (select acc from g)) to '$W/ko/genome_tax.tsv' (delimiter '\t', header true);
SQL
mv ko/genome_ko.tmp.parquet ko/genome_ko.parquet

#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -J thermo_extract
#SBATCH -o extract.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
W=$THERMO_WORK
cd $W
[ -s prot.tsv ] && [ -s genomes.tsv ] && exit 0
DB=$DUCKDB
P=$GTDB_PROTEOME_PARQUET
$DB <<SQL
set threads=32; set memory_limit='56GB'; set temp_directory='$W/tmp';
create table ogt as select * from read_csv('$W/ogt.tsv', delim='\t', header=false, columns={'acc':'varchar','ogt':'double'});
copy (select g.acc, o.ogt, g.domain, g.phylum, g.class, g."order", g.family, g.genus, g.species, g.completeness, g.contamination, g.gc_percentage
      from read_parquet('$P/genome.parquet') g join ogt o using (acc)) to '$W/genomes.tsv' (delimiter '\t', header true);
copy (select p.acc, split_part(p.eggnog5_ogs[1],'@',1) as cog, p.partial, rtrim(p.aa_seq,'*') as seq
      from read_parquet('$P/protein_v4/*.parquet') p
      where p.acc in (select acc from ogt)
        and p.eggnog5_ogs[1] like 'COG%@1|root'
        and length(p.aa_seq) between 60 and 301) to '$W/prot.tmp.tsv' (delimiter '\t', header true);
SQL
mv prot.tmp.tsv prot.tsv
wc -l genomes.tsv prot.tsv

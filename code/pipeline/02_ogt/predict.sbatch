#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 32
#SBATCH --mem=96G
#SBATCH -J thermo_pred
#SBATCH -o predict.%j.log
set -euo pipefail
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
W=$THERMO_WORK
cd $W
DB=$DUCKDB
P=$GTDB_PROTEOME_PARQUET
if [ ! -s cogcounts.tsv ]; then
$DB <<SQL
set threads=32; set memory_limit='80GB'; set temp_directory='$W/tmp';
create table keep as select acc from read_parquet('$P/genome.parquet') where completeness>=90 and contamination<=5
  union select acc from read_csv('$W/ogt.tsv', delim='\t', header=false, columns={'acc':'varchar','ogt':'double'});
create table cnt as select acc, split_part(eggnog5_ogs[1],'@',1) cog, count(*) n from read_parquet('$P/protein_v4/*.parquet')
  where eggnog5_ogs[1] like 'COG%@1|root' and acc in (select acc from keep) group by 1,2;
copy (select acc, string_agg(cog || ':' || n, ',') s from cnt group by acc) to '$W/cogcounts.tmp.tsv' (delimiter '\t', header false);
copy (select acc, domain, phylum, class, "order", family, genus, species, completeness, contamination, gc_percentage from read_parquet('$P/genome.parquet') where acc in (select acc from keep)) to '$W/genomes_all.tsv' (delimiter '\t', header true);
SQL
mv cogcounts.tmp.tsv cogcounts.tsv
fi
module load python/3.11.4
python3 "$PIPELINE/02_ogt/predict_ogt.py" cogcounts.tsv pred_ogt.tsv

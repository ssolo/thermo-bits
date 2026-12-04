#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -J thermo_ox
#SBATCH -o logs/ox.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# root-level COG repertoire of every genome in the covariate table, then the aerobe probability
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p ox tmp
DB=$DUCKDB
P=$GTDB_PROTEOME_PARQUET
if [ ! -s ox/genome_cog.tsv ]; then
$DB <<SQL
set threads=32; set memory_limit='56GB'; set temp_directory='$W/tmp';
create table g as select acc from read_csv('$W/cov_dt2.tsv', delim='\t', header=true, all_varchar=true);
copy (select acc, cog, count(*) as n from (select p.acc, split_part(unnest(p.eggnog5_ogs), '@', 1) as cog, unnest(p.eggnog5_ogs) as og
      from read_parquet('$P/protein_v4/*.parquet') p where p.acc in (select acc from g)) where og like 'COG%@1|root' group by 1, 2)
      to '$W/ox/genome_cog.tmp.tsv' (delimiter '\t', header false);
SQL
mv ox/genome_cog.tmp.tsv ox/genome_cog.tsv
fi
module load python/3.11.4
python $PIPELINE/06_covariates/oxygen_predict.py ox/aer_train.npz ox/genome_cog.tsv ox/p_aerobe.tsv

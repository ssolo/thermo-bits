#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 32
#SBATCH --mem=120G
#SBATCH -J thermo_arc2
#SBATCH -o logs/arc2.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
set -euo pipefail
W=$THERMO_WORK
cd $W; mkdir -p arc2
python3 $PIPELINE/01_genomes/pick_arc.py genomes_all.tsv pred_ogt.tsv cogcounts.tsv arc2/genomes.tsv arc2/acc.tsv
DB=$DUCKDB
P=$GTDB_PROTEOME_PARQUET
if [ ! -s arc2/prot.tsv ]; then
$DB <<SQL
set threads=32; set memory_limit='100GB'; set temp_directory='$W/tmp';
create table k as select * from read_csv('$W/arc2/acc.tsv', header=false, columns={'acc':'varchar'});
copy (select p.acc, split_part(p.eggnog5_ogs[1],'@',1) as cog, p.partial, rtrim(p.aa_seq,'*') as seq
      from read_parquet('$P/protein_v4/*.parquet') p
      where p.acc in (select acc from k) and p.eggnog5_ogs[1] like 'COG%@1|root'
        and length(p.aa_seq) between 60 and 301) to '$W/arc2/prot.tmp.tsv' (delimiter '\t', header true);
SQL
mv arc2/prot.tmp.tsv arc2/prot.tsv
fi
python3 $PIPELINE/03_families/select_fams_arc.py arc2/genomes.tsv arc2/prot.tsv arc2/fam_Archaea Archaea

#!/bin/bash
#SBATCH -p short
#SBATCH -t 2:00:00
#SBATCH -c 32
#SBATCH --mem=100G
#SBATCH -J tb_protids
#SBATCH -o protein_ids.%j.log
# Recover, for every sequence of the family FASTA files, the protein of the GTDB proteome
# database it was taken from: protein id, contig, coordinates, strand, the eggNOG 5 groups
# at all levels, KEGG orthologue and Pfam domains. A sequence is matched by genome,
# root COG and sequence (the keys with which select_fams.py took it).
# usage: source code/pipeline/config.sh; sbatch protein_ids.sbatch
set -euo pipefail
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
W=${THERMO_WORK:?}; DB=${DUCKDB:?}; P=${GTDB_PROTEOME_PARQUET:?}
O=$W/family_members; mkdir -p $O; cd $O
if [ ! -s seqs.tsv ]; then
for s in pred_bacteria:pred/fam_Bacteria measured_bacteria:fam_Bacteria archaea:arc2/fam_Archaea; do
  n=${s%%:*}; d=$W/${s#*:}
  for f in $d/*.fa; do
    awk -v n=$n -v c=$(basename $f .fa) 'BEGIN{OFS="\t"} /^>/{split(substr($0,2),a,"|"); acc=a[1]; next} {print n,c,acc,$0}' $f
  done
done > seqs.tmp.tsv
mv seqs.tmp.tsv seqs.tsv
fi
wc -l seqs.tsv
$DB <<SQL
set threads=32; set memory_limit='80GB'; set temp_directory='$O/tmp';
create table s as select * from read_csv('$O/seqs.tsv', delim='\t', header=false, quote='', columns={'set':'varchar','cog':'varchar','acc':'varchar','seq':'varchar'});
create table a as select distinct acc from s;
create table p as select protein_id, acc, split_part(eggnog5_ogs[1],'@',1) cog, rtrim(aa_seq,'*') seq, contig, "start", "end", strand, partial,
    array_to_string(eggnog5_ogs,';') eggnog5_ogs, kegg_ko, array_to_string(pfam,';') pfam
  from read_parquet('$P/protein_v4/*.parquet') where acc in (select acc from a) and eggnog5_ogs[1] like 'COG%@1|root' and length(aa_seq) between 60 and 301;
copy (select s.set, s.cog, s.acc, p.protein_id, p.contig, p."start", p."end", p.strand, p.partial, length(s.seq) length, md5(s.seq) seq_md5, p.eggnog5_ogs, p.kegg_ko, p.pfam
      from s left join p on s.acc=p.acc and s.cog=p.cog and s.seq=p.seq order by s.set, s.cog, s.acc) to '$O/family_members.tsv.gz' (delimiter '\t', header true, compression gzip);
copy (select (select count(*) from read_parquet('$P/genome.parquet')) n_genomes, (select count(*) from read_parquet('$P/genome.parquet') where completeness>=90 and contamination<=5) n_quality,
      (select count(*) from read_parquet('$P/protein_v4/*.parquet')) n_proteins) to '$O/db_counts.tsv' (delimiter '\t', header true);
SQL
cat db_counts.tsv; ls -la family_members.tsv.gz

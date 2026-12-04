#!/bin/bash
#SBATCH -p short
#SBATCH -t 1:00:00
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -J thermo_st
#SBATCH -o logs/st.%j.log
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# which sequences of our alignments have an identical AFDB structure (gtdb_structure, read only)
set -euo pipefail
W=$THERMO_WORK; cd $W; mkdir -p st
python3 - <<'PY'
import glob, hashlib, os
with open('st/aln_md5.tsv', 'w') as f:
    f.write('cog\tacc\togt\tbin\tmd5\n')
    for fn in sorted(glob.glob('pred/fam_Bacteria/aln/*.aln')):
        h = None; s = []
        def flush():
            if h: f.write('\t'.join([os.path.basename(fn)[:-4], h[0], h[1], h[2], hashlib.md5(''.join(s).replace('-', '').upper().rstrip('*').encode()).hexdigest()]) + '\n')
        for l in open(fn):
            if l[0] == '>': flush(); h = l[1:].strip().split('|'); s = []
            else: s.append(l.strip())
        flush()
PY
wc -l st/aln_md5.tsv
DB=$GTDB_STRUCTURE_DB
$DUCKDB -readonly $DB <<SQL
SET threads=8;
SHOW TABLES;
DESCRIBE entry;
COPY (SELECT a.cog, a.acc, a.ogt, a.bin, a.md5, e.* EXCLUDE (seq, plddt, seq_md5) FROM read_csv('st/aln_md5.tsv', delim='\t', header=true) a JOIN entry e ON e.seq_md5 = a.md5) TO 'st/hits.tsv' (DELIMITER '\t', HEADER);
SQL
wc -l st/hits.tsv; head -3 st/hits.tsv
cut -f1 st/hits.tsv | sort -u | wc -l
awk -F'\t' 'NR>1{print $4}' st/hits.tsv | sort | uniq -c

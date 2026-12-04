"""Tsuboyama 2023 single substitutions: compact table and a ProSST scoring set (wild types with an AlphaFold model whose
sequence matches). usage: tsu_prep.py <Dataset2_Dataset3 csv> <AlphaFold_model_PDBs dir> <set dir>   ASCII only."""
import sys, csv, re, os, collections
csv.field_size_limit(10**9)
F, P, S = sys.argv[1:4]; os.makedirs(S + '/pdb', exist_ok=True)
T = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def pdbseq(f):
    s = []; last = None
    for l in open(f):
        if l.startswith('ATOM') and l[12:16].strip() == 'CA':
            k = (l[21], l[22:27])
            if k != last: s.append(T.get(l[17:20], 'X')); last = k
    return ''.join(s)
wt = {}; rows = collections.defaultdict(list); pat = re.compile(r'^([A-Z])(\d+)([A-Z])$'); n = 0
for r in csv.DictReader(open(F)):
    n += 1
    if r['mut_type'] == 'wt' and r['name'] == r['WT_name']: wt[r['WT_name']] = r['aa_seq']
    m = pat.match(r['mut_type'])
    if m: rows[r['WT_name']].append((r['mut_type'], r['aa_seq'], r['deltaG'], r['dG_ML'], r['ddG_ML']))
print('rows', n, 'wild types', len(wt), 'with single substitutions', len(rows))
ok = 0; miss = collections.Counter()
with open(S + '/seqs.fa', 'w') as fa, open(S + '/tsu.tsv', 'w') as fo, open(S + '/map.tsv', 'w') as fm:
    fo.write('id\tmut\tdeltaG\tdG_ML\tddG_ML\n'); fm.write('id\tWT_name\n')
    for k, w in sorted(wt.items()):
        if k not in rows: miss['no singles'] += 1; continue
        f = P + '/' + k
        if not os.path.exists(f): miss['no model'] += 1; continue
        ps = pdbseq(f)
        if ps != w: miss['model sequence differs'] += 1; continue
        i = 'T%04d' % ok; ok += 1
        fa.write('>%s\n%s\n' % (i, w)); fm.write('%s\t%s\n' % (i, k))
        open('%s/pdb/%s.pdb' % (S, i), 'w').write(open(f).read())
        for mt, sq, a, b, c in rows[k]:
            m = pat.match(mt); j = int(m.group(2)) - 1
            if len(sq) == len(w) and w[j] == m.group(1) and sq[j] == m.group(3): fo.write('%s\t%s\t%s\t%s\t%s\n' % (i, mt, a, b, c))
print('set', ok, dict(miss))

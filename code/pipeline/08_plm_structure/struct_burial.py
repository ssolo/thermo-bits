#!/usr/bin/env python3
"""Burial per alignment column from AFDB models of sequences that are in the alignment.
usage: struct_burial.py hits.tsv alndir out.tsv
Per family up to 4 mesophile and 4 thermophile models (mean pLDDT >= 70, best first). Contact number = residues with
CB (CA for Gly) within 10 A. Residue i of the model is residue i of the ungapped aligned sequence (identical sequences)."""
import sys, os, gzip, tarfile, csv, collections
import numpy as np
hits, aln, out = sys.argv[1:4]
R = [r for r in csv.DictReader(open(hits), delimiter='\t') if float(r['mean_plddt']) >= 70]
pick = collections.defaultdict(list); cnt = collections.Counter()
for r in sorted(R, key=lambda r: -float(r['mean_plddt'])):
    c = 'meso' if r['bin'] == 'M' else 'hot' if r['bin'] in 'TH' else None
    if c is None or cnt[(r['cog'], c)] >= 4: continue
    cnt[(r['cog'], c)] += 1; r['cls'] = c; pick[r['tar']].append(r)
print('models', sum(len(v) for v in pick.values()), 'tars', len(pick), flush=True)
def parse(txt):
    names = []; X = {}; pl = {}; cb = {}
    it = iter(txt.split('\n'))
    for l in it:
        if l.startswith('_atom_site.'): names.append(l.strip().split('.')[1])
        elif l.startswith('ATOM') and names:
            f = l.split(); d = dict(zip(names, f)); i = int(d['label_seq_id']); a = d['label_atom_id']
            if a == 'CA' and i not in cb: X[i] = (float(d['Cartn_x']), float(d['Cartn_y']), float(d['Cartn_z'])); pl[i] = float(d['B_iso_or_equiv'])
            if a == 'CB': X[i] = (float(d['Cartn_x']), float(d['Cartn_y']), float(d['Cartn_z'])); cb[i] = 1
    n = max(X); P = np.array([X.get(i, (1e6, 1e6, 1e6)) for i in range(1, n + 1)])
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
    return (D < 10).sum(1) - 1, np.array([pl.get(i, 0) for i in range(1, n + 1)])
def alnmap(cog, acc):
    h = None; s = []
    for l in open(os.path.join(aln, cog + '.aln')):
        if l[0] == '>':
            if h == acc: break
            h = l[1:].split('|')[0]; s = []
        else: s.append(l.strip())
    if h != acc: return None
    return [j for j, c in enumerate(''.join(s)) if c != '-']
acc = collections.defaultdict(lambda: collections.defaultdict(lambda: {'meso': [], 'hot': [], 'pl': []}))
nm = 0
for t, rows in pick.items():
    try: tf = tarfile.open(t)
    except Exception as e: print('tar fail', t, e); continue
    for r in rows:
        try:
            cn, pl = parse(gzip.decompress(tf.extractfile('./' + r['member']).read()).decode())
        except Exception as e: print('fail', r['member'], e); continue
        m = alnmap(r['cog'], r['acc'])
        if m is None or len(m) != len(cn): print('len mismatch', r['cog'], r['acc']); continue
        for i, j in enumerate(m):
            if pl[i] >= 70: acc[r['cog']][j][r['cls']].append(cn[i]); acc[r['cog']][j]['pl'].append(pl[i])
        nm += 1
    tf.close()
print('mapped', nm, flush=True)
with open(out, 'w') as f:
    f.write('cog\tcol\tn\tcn\tcn_meso\tcn_hot\tplddt\n')
    for c in sorted(acc):
        for j in sorted(acc[c]):
            d = acc[c][j]; a = d['meso'] + d['hot']
            f.write('%s\t%d\t%d\t%.2f\t%s\t%s\t%.1f\n' % (c, j, len(a), np.mean(a), '%.2f' % np.mean(d['meso']) if d['meso'] else 'NA', '%.2f' % np.mean(d['hot']) if d['hot'] else 'NA', np.mean(d['pl'])))

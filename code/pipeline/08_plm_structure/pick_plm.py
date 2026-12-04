#!/usr/bin/env python3
"""Sequences for the protein language model study: per family n thermophile and n mesophile sequences, each from a
different order, with the same number of orders per phylum in both classes (one draw, fixed seed).
usage: pick_plm.py alndir outdir n hotbins [maxlen]
Writes outdir/seqs.fa (ungapped, id s<number>), outdir/map.tsv (id, cog, class, row header fields, length) and
outdir/aln/<cog>.aln (the chosen rows, aligned, id as name). ASCII only."""
import sys, os, glob, random, collections
aln, out, N, HOT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
MAXLEN = int(sys.argv[5]) if len(sys.argv) > 5 else 600
random.seed(7); os.makedirs(out + '/aln', exist_ok=True)
def read(fn):
    H, S = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip().split('|')); S.append([])
        else: S[-1].append(l.strip())
    return H, [''.join(s).upper() for s in S]
def groups(H, S, bins):
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    for i, h in enumerate(H):
        u = S[i].replace('-', '')
        if h[2] in bins and 50 <= len(u) <= MAXLEN and set(u) <= set('ACDEFGHIKLMNPQRSTVWY'): g[h[3]][h[4]].append(i)
    return g
k = 0
with open(out + '/seqs.fa', 'w') as fs, open(out + '/map.tsv', 'w') as fm:
    fm.write('id\tcog\tcls\tacc\togt\tbin\tphylum\torder\tgenus\tlen\n')
    for fn in sorted(glob.glob(aln + '/*.aln')):
        H, S = read(fn); cog = os.path.basename(fn)[:-4]
        gh, gm = groups(H, S, HOT), groups(H, S, 'M')
        slots = []
        for p in sorted(set(gh) & set(gm)): slots += [p] * min(len(gh[p]), len(gm[p]))
        if len(slots) < N: continue
        prof = collections.Counter(random.sample(slots, N))
        with open('%s/aln/%s.aln' % (out, cog), 'w') as fa:
            for cls, g in (('hot', gh), ('meso', gm)):
                for p, m in sorted(prof.items()):
                    for o in random.sample(sorted(g[p]), m):
                        i = random.choice(g[p][o]); k += 1; sid = 's%06d' % k; u = S[i].replace('-', '')
                        fs.write('>%s\n%s\n' % (sid, u)); fa.write('>%s\n%s\n' % (sid, S[i]))
                        fm.write('\t'.join([sid, cog, cls] + H[i][:6] + [str(len(u))]) + '\n')
print('sequences', k)

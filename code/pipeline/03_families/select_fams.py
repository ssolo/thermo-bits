#!/usr/bin/env python3
"""Pick single-copy short COG families present in thermophile and mesophile genomes.
usage: select_fams.py genomes.tsv prot.tsv outdir domain
One genome per (genus, temperature bin); header acc|ogt|bin|phylum|order|genus."""
import sys, os, random, collections, statistics
gfile, pfile, out, domain = sys.argv[1:5]
MIN_ORD = 8
random.seed(0)
def tbin(t):
    if t < 20: return 'C'
    if t <= 40: return 'M'
    if t < 50: return 'X'
    if t < 60: return 'W'
    if t < 75: return 'T'
    return 'H'
G = {}
with open(gfile) as f:
    h = f.readline().rstrip('\n').split('\t')
    for l in f:
        r = dict(zip(h, l.rstrip('\n').split('\t')))
        if r['domain'] != domain: continue
        if float(r['completeness']) < 90 or float(r['contamination']) > 5: continue
        r['ogt'] = float(r['ogt']); r['bin'] = tbin(r['ogt'])
        G[r['acc']] = r
print('genomes', len(G), collections.Counter(g['bin'] for g in G.values()))
fam = collections.defaultdict(lambda: collections.defaultdict(list))
with open(pfile) as f:
    f.readline()
    for l in f:
        acc, cog, partial, seq = l.rstrip('\n').split('\t')
        if acc in G: fam[cog][acc].append(seq)
print('cogs', len(fam))
os.makedirs(out, exist_ok=True)
kept = 0
with open(os.path.join(out, 'families.tsv'), 'w') as ft:
    ft.write('cog\tmedlen\tn_seq\tn_hot_orders\tn_meso_orders\n')
    for cog in sorted(fam):
        single = {a: s[0] for a, s in fam[cog].items() if len(s) == 1}
        if len(single) < 2 * MIN_ORD: continue
        if len(single) < 0.8 * len(fam[cog]): continue      # mostly single copy
        med = statistics.median(len(s) for s in single.values())
        if not (70 <= med <= 250): continue
        ok = {a: s for a, s in single.items() if 0.8 * med <= len(s) <= 1.2 * med and set(s) <= set('ACDEFGHIKLMNPQRSTVWY')}
        byg = collections.defaultdict(list)
        for a in ok: byg[(G[a]['genus'], G[a]['bin'])].append(a)
        pick = [random.choice(sorted(v)) for k, v in sorted(byg.items())]
        hot = {G[a]['order'] for a in pick if G[a]['bin'] in 'TH'}
        meso = {G[a]['order'] for a in pick if G[a]['bin'] == 'M'}
        if len(hot) < MIN_ORD or len(meso) < MIN_ORD: continue
        mes = [a for a in pick if G[a]['bin'] == 'M']
        if len(mes) > 400:
            drop = set(random.sample(mes, len(mes) - 400)); pick = [a for a in pick if a not in drop]
        with open(os.path.join(out, cog + '.fa'), 'w') as fo:
            for a in pick:
                g = G[a]
                fo.write('>%s|%.1f|%s|%s|%s|%s\n%s\n' % (a, g['ogt'], g['bin'], g['phylum'], g['order'], g['genus'], ok[a]))
        ft.write('%s\t%d\t%d\t%d\t%d\n' % (cog, med, len(pick), len(hot), len(meso)))
        kept += 1
print('kept', kept)

"""Meltome atlas per family: measured melting temperature of the same COG in a thermophile and a mesophile lysate, against the
extra information of that family. Proteins are assigned to COGs by the eggNOG cross-reference of UniProt; a COG is used for a
species only if exactly one measured protein of that species carries it.
usage: meltome_fam.py <table 2 xlsx> <dir of UniProt tsv parts> <family table tsv> [<family table tsv> ...] <out tsv>"""
import sys, glob, collections, openpyxl, numpy as np
SP = {'ma_0001': ('Oleispira', 15, 55), 'ma_0002': ('Bsub', 30, 60), 'ma_0003': ('Ecoli', 37, 67), 'ma_0006': ('Geobacillus', 55, 85), 'ma_0007': ('Picrophilus', 60, 90), 'ma_0008': ('Thermus', 70, 99)}
PAIRS = [('Geobacillus', 'Bsub'), ('Thermus', 'Ecoli'), ('Thermus', 'Bsub'), ('Geobacillus', 'Ecoli'), ('Picrophilus', 'Ecoli'), ('Ecoli', 'Bsub'), ('Bsub', 'Oleispira')]
cog = {}
for f in glob.glob(sys.argv[2] + '/part_*.tsv'):
    for l in open(f):
        r = l.rstrip('\n').split('\t')
        if r[0] != 'Entry' and len(r) > 3: cog[r[0]] = [c for c in r[3].split(';') if c.startswith('COG')]
w = openpyxl.load_workbook(sys.argv[1], read_only=True); TM = {}; CEN = {}; rng = np.random.default_rng(1)
for sh, (name, ogt, hi) in SP.items():
    by = collections.defaultdict(list); n = 0
    for r in list(w[sh].iter_rows(values_only=True))[1:]:
        if not r[0]: continue
        n += 1
        for c in cog.get(str(r[0]).split('_')[0], []): by[c].append((r[1], r[2]))
    TM[name] = {c: float(v[0][0]) for c, v in by.items() if len(v) == 1 and isinstance(v[0][0], (int, float))}
    CEN[name] = {c: float(hi) for c, v in by.items() if len(v) == 1 and v[0][1] == 'non-melter'}
    print('%-12s OGT %d proteins %d  COGs single with Tm %d, non-melters %d' % (name, ogt, n, len(TM[name]), len(CEN[name])))
def rank(x): return np.argsort(np.argsort(x)).astype(float)
def sp(x, y): return np.corrcoef(rank(x), rank(y))[0, 1]
def boot(x, y, f):
    b = []
    for _ in range(2000):
        j = rng.integers(0, len(x), len(x)); b.append(f(x[j], y[j]))
    return np.percentile(b, 2.5), np.percentile(b, 97.5)
rows = []
for ft in sys.argv[3:-1]:
    L = [l.rstrip('\n').split('\t') for l in open(ft)]; h = L[0]; F = {r[0]: dict(zip(h[1:], map(float, r[1:]))) for r in L[1:]}
    print('\n== %s (%d families)' % (ft, len(F)))
    for a, b in PAIRS:
        for cens in (False, True):
            ta = dict(CEN[a], **TM[a]) if cens else TM[a]; tb = dict(CEN[b], **TM[b]) if cens else TM[b]
            C = [c for c in F if c in ta and c in tb]
            if len(C) < 15: continue
            dT = np.array([ta[c] - tb[c] for c in C]); dD = np.array([(F[c]['KL_hot'] - F[c]['KL_meso']) * F[c]['L'] for c in C]); Ln = np.array([F[c]['L'] for c in C])
            r1 = sp(dT, dD); lo, hi = boot(dT, dD, sp); r2 = sp(dT, dD / Ln); lo2, hi2 = boot(dT, dD / Ln, sp); r3 = sp(dT * Ln, dD); s = np.polyfit(dT, dD, 1)[0]; slo, shi = boot(dT, dD, lambda x, y: np.polyfit(x, y, 1)[0])
            print('%-11s - %-9s %s n %3d  dTm median %5.1f (sd %4.1f)  dD median %5.1f | Spearman dD~dTm %+.2f [%+.2f, %+.2f]  per residue %+.2f [%+.2f, %+.2f]  dD~dTm*L %+.2f | slope %+.3f [%+.3f, %+.3f] bits/K' % (
                a, b, 'cens' if cens else 'Tm  ', len(C), np.median(dT), dT.std(), np.median(dD), r1, lo, hi, r2, lo2, hi2, r3, s, slo, shi))
            if not cens:
                for c, t, d, l in zip(C, dT, dD, Ln): rows.append((ft, a, b, c, int(l), ta[c], tb[c], t, d))
with open(sys.argv[-1], 'w') as fo:
    fo.write('table\thot\tmeso\tcog\tL\tTm_hot\tTm_meso\tdTm\tdD_bits\n')
    for r in rows: fo.write('%s\t%s\t%s\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.3f\n' % r)

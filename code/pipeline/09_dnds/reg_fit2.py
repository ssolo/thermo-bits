"""Information per domain of random samples against temperature, genome size, GC content and dN/dS together.
usage: reg_fit2.py res_n8.tsv.gz
Input: analyze_reg2.py (one row per family and draw). The information of a family is centred on its mean over draws and averaged
over the families of a draw; ordinary least squares over draws. For every block: R2 alone, and the R2 lost when the block is
left out of the model with all blocks (unique). Coefficients of the four variable model with and without the phylum mix,
intervals by resampling draws."""
import sys, gzip, numpy as np
f = gzip.open(sys.argv[1], 'rt'); H = f.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(H)}
num = [c for c in H if c not in ('cog', 'var')]
cogs = {}; rows = []; var = {}
for l in f:
    p = l.rstrip('\n').split('\t')
    try: v = [float(p[ix[c]]) for c in num]
    except ValueError: continue
    rows.append([cogs.setdefault(p[0], len(cogs))] + v); var[int(v[0])] = p[ix['var']]
A = np.array(rows); c = {n: A[:, i + 1] for i, n in enumerate(num)}; fam = A[:, 0].astype(int); draw = c['draw'].astype(int)
bits = c['KL'] * c['L']; c['gc2'] = (c['gc_percentage'] - 52) ** 2; c['size2'] = c['logsize'] * np.log2(10)
nf = np.bincount(fam); y0 = bits - (np.bincount(fam, bits) / nf)[fam]
def perdraw(y): return np.bincount(draw, y, minlength=draw.max() + 1) / np.maximum(np.bincount(draw, minlength=draw.max() + 1), 1)
nd = np.bincount(draw, minlength=draw.max() + 1); keep = nd >= 200
print('rows', len(A), 'families', len(cogs), 'draws', len(nd), 'kept (200 families or more)', keep.sum())
y = perdraw(y0)[keep]; ph = [n for n in num if n.startswith('ph_')]
X = {n: perdraw(c[n])[keep] for n in ['ogt', 'size2', 'gc_percentage', 'gc2', 'lomega', 'pd', 'p_aerobe', 'mag', 'host_any'] + ph}
print('sd over draws %.2f bits; ranges: temperature %.1f to %.1f, genome size %.2f to %.2f Mb, GC %.1f to %.1f, dN/dS %.4f to %.4f' % (y.std(), X['ogt'].min(), X['ogt'].max(), 2 ** X['size2'].min() / 1e6, 2 ** X['size2'].max() / 1e6, X['gc_percentage'].min(), X['gc_percentage'].max(), 2 ** X['lomega'].min(), 2 ** X['lomega'].max()))
vd = np.array([var[d] for d in np.where(keep)[0]]); print('draws by window variable:', ' '.join('%s %d' % (v, (vd == v).sum()) for v in sorted(set(vd))))
def fit(cols, idx=None):
    M = np.column_stack([np.ones(len(y))] + [X[n] for n in cols]); yy = y
    if idx is not None: M, yy = M[idx], y[idx]
    b = np.linalg.lstsq(M, yy, rcond=None)[0]; return b, 1 - ((yy - M @ b) ** 2).sum() / ((yy - yy.mean()) ** 2).sum()
B = [('temperature', ['ogt']), ('genome size', ['size2']), ('GC', ['gc_percentage', 'gc2']), ('dN/dS', ['lomega']), ('tree span', ['pd']), ('phylum mix', ph)]
full = sum([b[1] for b in B], []); R = fit(full)[1]; four = sum([b[1] for b in B[:4]], []); R4 = fit(four)[1]
print('\n%-14s alone  unique in the four  unique in all' % 'block')
for bn, cols in B:
    u4 = R4 - fit([n for n in four if n not in cols])[1] if bn in ('temperature', 'genome size', 'GC', 'dN/dS') else float('nan')
    print('%-14s %.3f  %.3f  %.3f' % (bn, fit(cols)[1], u4, R - fit([n for n in full if n not in cols])[1]))
print('four variables R2 %.3f, all blocks R2 %.3f' % (R4, R))
half = fam % 2 == 0
def pdm(m): return (np.bincount(draw[m], y0[m], minlength=draw.max() + 1) / np.maximum(np.bincount(draw[m], minlength=draw.max() + 1), 1))[keep]
r = np.corrcoef(pdm(half), pdm(~half))[0, 1]; print('split-half r %.3f, reproducible share %.3f' % (r, 2 * r / (1 + r)))
rng = np.random.default_rng(1)
for name, cols in (('four variables', four), ('four variables and tree span', four + ['pd']), ('all blocks', full)):
    b = fit(cols)[0]; bs = np.array([fit(cols, rng.integers(0, len(y), len(y)))[0] for _ in range(500)]); lo, hi = np.percentile(bs, [2.5, 97.5], 0)
    lab = {'ogt': 'bits per K', 'size2': 'bits per doubling of genome size', 'lomega': 'bits per doubling of dN/dS', 'gc_percentage': 'bits per point of GC', 'gc2': 'bits per (GC - 52)^2', 'pd': 'bits per unit tree span'}
    print('\n' + name + ':'); [print('  %-34s %+.3f (%+.3f to %+.3f)' % (lab[n], b[i + 1], lo[i + 1], hi[i + 1])) for i, n in enumerate(cols) if n in lab]
print('\ncorrelations of the sample means over draws:')
k = ['ogt', 'size2', 'gc_percentage', 'lomega', 'pd']; C = np.corrcoef(np.array([X[n] for n in k] + [y]))
for i, n in enumerate(k + ['bits']): print('  %-14s' % n + ' '.join('%+.2f' % v for v in C[i]))
print('\nsubsets of draws, four variable model:')
for v in sorted(set(vd)):
    m = np.where(vd == v)[0]
    if len(m) > 30: b, r2 = fit(four, m); print('  window on %-14s n %4d R2 %.3f  per K %+.3f  per doubling of size %+.2f  per doubling of dN/dS %+.2f' % (v, len(m), r2, b[1], b[2], b[5]))

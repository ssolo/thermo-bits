#!/usr/bin/env python3
"""Windows of growth temperature (five windows, eight draws, free branch lengths): the table of the SI, the prediction
gamma ddG(T) for the genomes drawn and for the pools, fits and sensitivity, tree length ratios, and the additive-sites
expectation for the accepted fraction. Writes analysis/windows.json (read by fig2_pnas.py and the SI tables) and prints a summary. The fits and the genomes
of every draw come from analysis/win_src.py: by default the eight draws fitted on Deigo (sets w32 and hot of ratefit/out3),
with WINDOWS_SRC=mac2 the two draws fitted on the Mac (the version up to 3 Dec 2026, kept in analysis/two_draws_20261203;
with WINDOWS_JSON set, the output goes there instead of analysis/windows.json). Reads only. ASCII only.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 analysis/windows.py > analysis/windows.txt"""
import glob, os, sys, json, warnings, numpy as np, pandas as pd
from math import erf, sqrt, pi, exp
warnings.filterwarnings('ignore'); rng = np.random.default_rng(1); LN2 = np.log(2)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
sys.path.insert(0, HERE); import win_src
WN = ["50_55", "55_60", "60_65", "65_70", "70_200"]; SEEDS = win_src.SEEDS; GAM = 0.69
print('source %s, draws %s' % (win_src.SRC, ' '.join(str(s) for s in SEEDS)))
g = pd.read_csv(paths.GENOMES, sep='\t'); g = g[g.domain == 'Bacteria']
TG = dict(zip(g.acc, g.ogt)); PH = dict(zip(g.acc, g.phylum))
# integral of the unfolding entropy from 0 to Tk (kcal/mol) for a domain of L residues; icpt = 1 adds the intercepts
# of the fits against chain length (dS = 16.8 L + 85 J/(K mol) at 385 K, dCp = 62 L - 530 J/(K mol))
def G(Tk, L, icpt=0):
    Tk = np.asarray(Tk, float); A = Tk; Bq = Tk * np.log(Tk / 385.0) - Tk
    return ((16.8 * L + 85.0 * icpt) * A + (62.0 * L - 530.0 * icpt) * Bq) / 4184.0
TM = {'Tg': lambda t: t + 273.15, 'Tg+14': lambda t: t + 14 + 273.15, 'Tg+25': lambda t: t + 25 + 273.15,
      '0.84Tg+22': lambda t: 0.84 * t + 22 + 273.15, '0.62Tg+42.9': lambda t: 0.62 * t + 42.9 + 273.15}
def lohi(w): a, b = w.split('_'); return float(a), float(b)
t1 = g.ogt.map(lambda x: float('%.1f' % x))     # classes as the sampler draws them (ratefit/rf2.py candidates): temperatures with one decimal, as in the
meso = g[(t1 >= 20) & (t1 <= 40)]                # alignment headers; thermophiles of a window lo <= t < hi, mesophiles 20 <= t <= 40 (means from the table values)
pool = {w: g[(t1 >= lohi(w)[0]) & (t1 < lohi(w)[1])] for w in WN}
def ci(x, f=np.mean, B_=4000):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; bs = [f(x[rng.integers(0, len(x), len(x))]) for _ in range(B_)]
    return [float(f(x))] + [float(v) for v in np.percentile(bs, [2.5, 97.5])]
# ---- per family and draw
RAW = {}
for w in WN:
    d = win_src.raw(w).copy()
    d['free'] = d.iqfree_D_t - d.iqfree_D_m; d['lr'] = np.log(d.iqfree_len_t / d.iqfree_len_m); d['cnt'] = d.counts_t - d.counts_m
    d['red'] = d.red_D_t - d.red_D_m; d['lred'] = np.log(d.tred_t / d.tred_m); d['lsub'] = np.log((d.tsub_t / d.tred_t) / (d.tsub_m / d.tred_m))
    d['lrr'] = d.lr - d.lred
    RAW[w] = d[np.isfinite(d.free) & np.isfinite(d.lr)].copy()
# ---- genomes drawn (replayed draws)
DR = {}
for w in WN:
    x = win_src.draws(w); x['T'] = x.acc.map(TG); x['ph'] = x.acc.map(PH); assert x['T'].notna().all()
    DR[w] = x
chk = []
for w in WN:
    x = DR[w]; n = x[x.cls == 't'].groupby(['seed', 'cog']).size(); nm = x[x.cls == 'm'].groupby(['seed', 'cog']).size()
    d = RAW[w].set_index(['seed', 'cog']); j = d.join(n.rename('nt'), how='left').join(nm.rename('nmm'), how='left')
    chk.append((w, len(j), int(j.nt.isna().sum()), float((j.nt == j.n).mean()), float((j.nmm == j.n).mean())))
print('replay check (window, family-draws fitted, missing in replay, share with n_t equal, share with n_m equal):'); [print('  ', c) for c in chk]
# per family and draw: temperatures drawn and the entropy integrals
FAM = {}
for w in WN:
    x = DR[w]; d = RAW[w].set_index(['seed', 'cog']); L = d.L
    x = x.set_index(['seed', 'cog']); x = x[x.index.isin(d.index)]
    agg = {}
    for cls in 'tm':
        y = x[x.cls == cls]; gb = y.groupby(level=[0, 1])
        agg['T' + cls] = gb['T'].mean(); agg['nph' + cls] = gb['ph'].nunique()
        for nm, tm in TM.items():
            y2 = y.assign(a=tm(y['T'].values), b=tm(y['T'].values) * np.log(tm(y['T'].values) / 385.0) - tm(y['T'].values))
            agg['A' + cls + nm] = y2.groupby(level=[0, 1])['a'].mean(); agg['B' + cls + nm] = y2.groupby(level=[0, 1])['b'].mean()
    a = pd.DataFrame(agg).reindex(d.index); a['L'] = L
    for nm in TM:
        dA = a['At' + nm] - a['Am' + nm]; dB = a['Bt' + nm] - a['Bm' + nm]
        a['dG_' + nm] = (16.8 * a.L * dA + 62.0 * a.L * dB) / 4184.0
        a['dGi_' + nm] = ((16.8 * a.L + 85.0) * dA + (62.0 * a.L - 530.0) * dB) / 4184.0
    d = d.join(a.drop(columns=['L']))
    FAM[w] = d.reset_index()
P = {w: FAM[w].groupby('cog').mean(numeric_only=True) for w in WN}
for w in WN: P[w]['nd'] = FAM[w].groupby('cog').size()
common = set.intersection(*[set(P[w].index) for w in WN]); four = set.intersection(*[set(P[w].index) for w in WN[:4]])
anyw = set.union(*[set(P[w].index) for w in WN])
OUT = {'windows': [], 'gamma': GAM, 'n_common': len(common), 'n_four': len(four), 'n_any': len(anyw),
       'meso_pool': {'n': int(len(meso)), 'T': float(meso.ogt.mean())}}
print('\nmesophile pool n %d mean %.2f C | families: any window %d, all five %d, the four below 70 C %d' % (len(meso), meso.ogt.mean(), len(anyw), len(common), len(four)))
print('\nwindow  fam draws/fam   L   n/class phyla_t | pool n phyla T | drawn T_t  T_m | excess free mean (95%) se median | by draw | common (95%) | four | counts | RED fit')
for w in WN:
    p = P[w]; e = ci(p.free); se = float(np.std([p.free.values[rng.integers(0, len(p), len(p))].mean() for _ in range(2000)]))
    bys = [float(FAM[w][FAM[w].seed == s].groupby('cog').free.mean().mean()) for s in SEEDS]
    cm = ci(p.free[p.index.isin(common)]); fo = float(p.free[p.index.isin(four)].mean()) if w != '70_200' else float('nan')
    row = dict(w=w, fam=int(len(p)), draws=float(p.nd.mean()), L=float(p.L.mean()), n=float(p.n.mean()), nphyla=float(p.nphyla.mean()),
               nph_t=float(p.npht.mean()), nph_m=float(p.nphm.mean()), pool_n=int(len(pool[w])), pool_phyla=int(pool[w].phylum.nunique()),
               pool_T=float(pool[w].ogt.mean()), Tt=float(p.Tt.mean()), Tm=float(p.Tm.mean()), free=e, se=se, median=float(p.free.median()),
               by_seed=bys, sd_draws=float(np.std(bys, ddof=1)), common=cm, four=fo, counts=ci(p.cnt), red=ci(p.red))
    OUT['windows'].append(row)
    print('%-7s %4d %.2f %6.1f %5.1f %5.1f | %5d %3d %.2f | %.2f %.2f | %5.2f (%5.2f to %5.2f) %.2f %5.2f | %s | %5.2f (%5.2f to %5.2f) | %5.2f | %5.1f | %5.1f' % (
        w, row['fam'], row['draws'], row['L'], row['n'], row['nphyla'], row['pool_n'], row['pool_phyla'], row['pool_T'], row['Tt'], row['Tm'], *e, se, row['median'], ' '.join('%5.2f' % v for v in bys), *cm, fo, row['counts'][0], row['red'][0]))
# ---- covariance of the window means (bootstrap over families, jointly)
W = pd.concat([P[w].free.rename(w) for w in WN], axis=1); y = W.mean().values
bs = np.array([W.iloc[rng.integers(0, len(W), len(W))].mean().values for _ in range(4000)]); C = np.cov(bs.T); Ci = np.linalg.inv(C)
def gls(X, yy=y):
    X = np.atleast_2d(X).T if np.ndim(X) == 1 else X; bb = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ yy); r = yy - X @ bb; return bb, float(r @ Ci @ r)
def fitrow(Gk):
    bb, chi = gls(Gk / LN2); boot = np.array([gls(Gk / LN2, s)[0][0] for s in bs[:2000]]); r = y - GAM * Gk / LN2
    return dict(ddG=[float(v) for v in Gk], gamma=float(bb[0]), gamma_ci=[float(v) for v in np.percentile(boot, [2.5, 97.5])], chi2_fit=chi,
                bits=[float(v) for v in GAM * Gk / LN2], chi2_069=float(r @ Ci @ r), resid=[float(v) for v in r])
Lm = np.array([P[w].L.mean() for w in WN])
OUT['fits'] = {}
print('\nprediction ddG (kcal/mol) per window, fitted gamma (95%), chi2 of the fit (4 d.f.), bits at gamma 0.69, chi2 at 0.69 (5 d.f.)')
for nm, tm in TM.items():
    Gd = np.array([P[w]['dG_' + nm].mean() for w in WN]); Gi = np.array([P[w]['dGi_' + nm].mean() for w in WN])
    Gp = np.array([Lm[i] * (G(tm(pool[w].ogt.values), 1.0).mean() - G(tm(meso.ogt.values), 1.0).mean()) for i, w in enumerate(WN)])
    for lab, Gk in (('drawn', Gd), ('drawn+icpt', Gi), ('pool', Gp)):
        f = fitrow(Gk); OUT['fits'][nm + '|' + lab] = f
        print('Tm = %-12s %-10s ddG %s | gamma %.2f (%.2f to %.2f) chi2 %.1f | bits %s chi2 %.1f' % (nm, lab, np.round(Gk, 1), f['gamma'], *f['gamma_ci'], f['chi2_fit'], np.round(f['bits'], 1), f['chi2_069']))
f = OUT['fits']['Tg+14|drawn']; print('residuals at gamma 0.69 (Tg+14, drawn): %s' % np.round(f['resid'], 2))
# without the coolest window
def gls_sub(Gk, idx, gam=GAM):
    Cs = np.linalg.inv(C[np.ix_(idx, idx)]); r = (y - gam * Gk / LN2)[idx]; return float(r @ Cs @ r)
Gd14 = np.array(OUT['fits']['Tg+14|drawn']['ddG']); print('chi2 at 0.69 without the coolest window (4 d.f.): %.1f' % gls_sub(Gd14, [1, 2, 3, 4]))
for gm in (1.5, 2.2): print('gamma %.1f (Tg+14, drawn): chi2 %.0f' % (gm, gls_sub(Gd14, [0, 1, 2, 3, 4], gm)))
# straight lines in the temperature drawn
Tt = np.array([P[w].Tt.mean() for w in WN]); Tm_ = float(np.mean([P[w].Tm.mean() for w in WN]))
bb, chi = gls(Tt - Tm_); print('\nproportional to (T - %.1f): %.3f bits/K chi2 %.1f (4 d.f.)' % (Tm_, bb[0], chi)); OUT['prop'] = dict(slope=float(bb[0]), chi2=chi, Tm=Tm_)
X = np.c_[np.ones(5), Tt]; bb, chi = gls(X); zb = []
for s in bs[:2000]: b2, _ = gls(X, s); zb.append(-b2[0] / b2[1])
print('straight line: slope %.3f bits/K, zero at %.1f C (se %.1f), chi2 %.1f (3 d.f.)' % (bb[1], -bb[0] / bb[1], np.std(zb), chi))
OUT['line'] = dict(slope=float(bb[1]), zero=float(-bb[0] / bb[1]), zero_se=float(np.std(zb)), chi2=chi)
# within-family slope on the common families
cw = W.loc[sorted(common)]; sl = np.array([np.polyfit(Tt, cw.values[i], 1)[0] for i in range(len(cw))]); OUT['within_slope'] = ci(sl)
print('within-family slope, %d common families: %.3f (%.3f to %.3f) bits/K' % (len(cw), *OUT['within_slope']))
# ---- tree lengths
print('\nwindow | tree length ratio free (95%) | per RED (95%) | markers per RED | RED spanned ratio')
for i, w in enumerate(WN):
    p = P[w]; r = [float(np.exp(v)) for v in ci(p.lr)]; rr = [float(np.exp(v)) for v in ci(p.lrr)]; ms = float(np.exp(p.lsub.mean())); rd = float(np.exp(p.lred.mean()))
    OUT['windows'][i].update(len_ratio=r, len_ratio_red=rr, markers_red=ms, red_ratio=rd)
    print('%-7s | %.3f (%.3f to %.3f) | %.3f (%.3f to %.3f) | %.3f | %.3f' % (w, *r, *rr, ms, rd))
V = pd.concat([P[w].lrr.rename(w) for w in WN], axis=1)
db = [(lambda b: b[WN[-1]].mean() - b[WN[0]].mean())(V.iloc[rng.integers(0, len(V), len(V))]) for _ in range(4000)]
OUT['lrr_hot_minus_cool'] = [float(V[WN[-1]].mean() - V[WN[0]].mean())] + [float(v) for v in np.percentile(db, [2.5, 97.5])]
print('log tree length ratio per RED, hottest minus coolest: %.3f (%.3f to %.3f)' % tuple(OUT['lrr_hot_minus_cool']))
# ---- accepted fraction, additive sites (rare mutations): h -> h (1 + eps), eps = ddG / (h L)
h, sd = 1.0, 1.7; z = h / sd
def Phi(v): return 0.5 * (1 + erf(v / sqrt(2)))
Hz = exp(-z * z / 2) / sqrt(2 * pi) / (1 - Phi(z))
eps = Gd14 / (h * Lm); acc = np.array([(1 - Phi(z * (1 + e))) / (1 - Phi(z)) for e in eps])
OUT['accepted'] = dict(h=h, sd=sd, base=float(2 * (1 - Phi(z))), eps=[float(v) for v in eps], ratio=[float(v) for v in acc],
                       per_bit_L140=float(Hz / (2 * z * 140.0) * LN2), a=float(z * Hz))
obs = np.array([w_['len_ratio'][0] for w_ in OUT['windows']]); obr = np.array([w_['len_ratio_red'][0] for w_ in OUT['windows']])
print('\naccepted fraction, rare mutations and a hard wall: %.3f; additive sites: eps %s ratio %s' % (2 * (1 - Phi(z)), np.round(eps, 3), np.round(acc, 3)))
print('share of the observed reduction: raw %s, per RED %s' % (np.round((1 - acc) / (1 - obs), 2), np.round((1 - acc) / (1 - obr), 2)))
print('reduction per bit: expected %.4f (L = 140; a = z H(z) = %.2f); observed raw %s, per RED %s' % (OUT['accepted']['per_bit_L140'], z * Hz, np.round((1 - obs) / y, 4), np.round((1 - obr) / y, 4)))
# ---- main design and control (free branch lengths), for reference
def tab(prefix, seeds):
    fs = [f for s in seeds for f in glob.glob(paths.OUT2_DEIGO + '/' + prefix + s + '/part_*.tsv') if os.path.getsize(f) > 0]
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); d = d[d.cog.notna()]
    d['free'] = d.iqfree_D_t - d.iqfree_D_m; d['lr'] = np.log(d.iqfree_len_t / d.iqfree_len_m); d['lrr'] = d.lr - np.log(d.tred_t / d.tred_m)
    d = d[np.isfinite(d.free) & np.isfinite(d.lr)]; return d.groupby('cog')[['free', 'lr', 'lrr', 'L', 'n', 'nphyla']].mean()
PD = json.load(open(os.path.join(paths.ANALYSIS, 'pooled_designs.json'))) if os.path.exists(os.path.join(paths.ANALYSIS, 'pooled_designs.json')) else None
for nm, pre, seeds in (('main', 'axisR_s', ['7101', '8101', '9101']), ('control', 'axisR_s', ['7201_mm', '8201_mm']), ('dated', 'axis_s', ['7001', '8001', '9001'])):
    p = tab(pre, seeds); e = ci(p.free); r = [float(np.exp(v)) for v in ci(p.lr)]; rr = [float(np.exp(v)) for v in ci(p.lrr)]
    OUT[nm] = dict(fam=int(len(p)), free=e, len_ratio=r, len_ratio_red=rr, L=float(p.L.mean()), n=float(p.n.mean()), nphyla=float(p.nphyla.mean()))
    if PD is not None:            # the pooled designs do not depend on the draws of the windows: bootstrap intervals as first computed (3 Dec 2026),
        o = PD[nm]                # so that they do not move with the random numbers that the windows consume; the means are checked to be the same
        assert o['fam'] == OUT[nm]['fam'] and abs(o['free'][0] - e[0]) < 1e-9 and abs(o['len_ratio'][0] - r[0]) < 1e-9 and abs(o['len_ratio_red'][0] - rr[0]) < 1e-9, nm
        OUT[nm] = o; e, r, rr = o['free'], o['len_ratio'], o['len_ratio_red']
    print('%-8s %d families, L %.1f, n %.1f, phyla %.1f: excess %.2f (%.2f to %.2f); tree length ratio %.3f (%.3f to %.3f); per RED %.3f (%.3f to %.3f)' % (nm, len(p), p.L.mean(), p.n.mean(), p.nphyla.mean(), *e, *r, *rr))
# ---- added 4 Dec 2026; no random numbers are drawn here, so that the two-draw mode reproduces the output of 3 Dec
rat = bs[:, 4] / bs[:, 0]; dif = bs[:, 4] - bs[:, 0]; sb = np.array([gls(X, s)[0] for s in bs[:2000]]); mb = np.array(OUT['fits']['Tg+14|drawn']['bits'])
OUT['ratio_hot_cool'] = [float(y[4] / y[0])] + [float(v) for v in np.percentile(rat, [2.5, 97.5])]
OUT['diff_hot_cool'] = [float(y[4] - y[0])] + [float(v) for v in np.percentile(dif, [2.5, 97.5])]
OUT['line']['slope_ci'] = [float(v) for v in np.percentile(sb[:, 1], [2.5, 97.5])]; OUT['line']['slope_se'] = float(np.std(sb[:, 1]))
OUT['line']['zero_ci'] = [float(v) for v in np.percentile(-sb[:, 0] / sb[:, 1], [2.5, 97.5])]
OUT['model_ratio_hot_cool'] = float(mb[4] / mb[0]); OUT['T_ratio_hot_cool'] = float((Tt[4] - Tm_) / (Tt[0] - Tm_)); OUT['seeds'] = list(SEEDS); OUT['source'] = win_src.SRC
OUT['first2'] = [float(FAM[w][FAM[w].seed.isin((71001, 72001))].groupby('cog').free.mean().mean()) for w in WN]
OUT['family_draws'] = [int(len(FAM[w])) for w in WN]
OUT['se_window'] = [float(np.sqrt(C[i, i])) for i in range(5)]
print('\nhottest over coolest window: measured %.2f (%.2f to %.2f), model %.2f, distance in temperature from the mesophiles %.2f; hottest minus coolest %.2f (%.2f to %.2f) bits'
      % (*OUT['ratio_hot_cool'], OUT['model_ratio_hot_cool'], OUT['T_ratio_hot_cool'], *OUT['diff_hot_cool']))
print('straight line: slope %.3f (%.3f to %.3f; se %.3f) bits/K, zero at %.1f C (%.1f to %.1f)' % (OUT['line']['slope'], *OUT['line']['slope_ci'], OUT['line']['slope_se'], OUT['line']['zero'], *OUT['line']['zero_ci']))
print('family-draws fitted per window: %s (total %d); sd between draws of the window mean: %s; draws 71001 and 72001 alone: %s'
      % (OUT['family_draws'], sum(OUT['family_draws']), ' '.join('%.2f' % w_['sd_draws'] for w_ in OUT['windows']), ' '.join('%.2f' % v for v in OUT['first2'])))
json.dump(OUT, open(os.environ.get('WINDOWS_JSON', paths.ANALYSIS + '/windows.json'), 'w'), indent=1)

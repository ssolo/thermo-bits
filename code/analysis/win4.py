#!/usr/bin/env python3
"""Four analyses on the windows of growth temperature, launched on Deigo on 3 Dec 2026 (ratefit/out3, record in
ratefit/out3/launch_ids.txt): i) the windows with at most 14 genomes per class, ii) the window of 70 C or above with
two or four orders per phylum and IQ-TREE 2.3.6 or 3.0.1, iii) the jackknife over phyla for the windows, iv) mesophiles
of 33 to 38 C against mesophiles of 20 to 27 C. Conventions of analysis/windows.py (free branch lengths: excess =
iqfree_D_t - iqfree_D_m, bits per domain; per family the mean over draws, then the mean over families with a bootstrap
over families) and of ratefit/jack_summ.py (delete-a-group jackknife over phyla). Reads ratefit/out3/cat (one file per
run, collect3.sh), ratefit/out3/draws (genomes of every draw, replay4.py), ratefit/out2_mac and analysis/windows.json.
Writes analysis/win4.json; reads only otherwise. Sections without output files are skipped. ASCII only.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 analysis/win4.py > analysis/win4.txt      (WIN4_CAT=<dir> for another copy of out3/cat,
WIN4_JSON=<file> for another output file)"""
import glob, os, sys, json, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); rng = np.random.default_rng(1); LN2 = np.log(2)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
CAT = os.environ.get('WIN4_CAT', paths.OUT3_CAT); DRW = paths.OUT3_DRAWS
sys.path.insert(0, HERE); import win_src          # the samples of the paper: every draw of the five windows (WINDOWS_SRC)
WN = ["50_55", "55_60", "60_65", "65_70", "70_200"]; S2 = (71001, 72001); S4 = S2 + (73001, 74001); S8 = S4 + (75001, 76001, 77001, 78001)
GAM = 0.69; TMREL = {'Tg': 0.0, 'Tg+14': 14.0, 'Tg+25': 25.0}
g = pd.read_csv(paths.GENOMES, sep='\t'); g = g[g.domain == 'Bacteria']
TG = dict(zip(g.acc, g.ogt)); PH = dict(zip(g.acc, g.phylum)); WJ = json.load(open(paths.ANALYSIS + '/windows.json')); OUT = {}
COV = pd.read_csv(paths.RATE_COV, sep='\t').set_index('acc')[['genome_size', 'gc_percentage', 'mag', 'host_any']]
def ols(Q, ycol, xcols, B_=2000):          # least squares over families with a bootstrap over families: n, coefficients (intercept first), 95% limits
    Q = Q[[ycol] + list(xcols)].dropna(); X = np.column_stack([np.ones(len(Q))] + [Q[c].values for c in xcols]); y = Q[ycol].values
    b = np.linalg.lstsq(X, y, rcond=None)[0]; rng = np.random.default_rng(1); bb = []
    for _ in range(B_):
        i = rng.integers(0, len(Q), len(Q)); bb.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0])
    lo, hi = np.percentile(np.array(bb), [2.5, 97.5], axis=0)
    return len(Q), [[float(b[k]), float(lo[k]), float(hi[k])] for k in range(len(b))]
def fefit(d, y, xs, fe=('cog',), B_=1000):
    """least squares of y on xs within the groups fe (fixed effects), bootstrap over families: per regressor [coefficient, 2.5%, 97.5%], families, rows"""
    xs = list(xs); d = d[np.isfinite(d[[y] + xs]).all(axis=1)]; g = d.groupby(list(fe)); Z = np.column_stack([(d[c] - g[c].transform('mean')).values for c in [y] + xs])
    u, inv = np.unique(d.cog.values, return_inverse=True); k = len(xs); XX = np.zeros((len(u), k, k)); XY = np.zeros((len(u), k))
    for a in range(k):
        np.add.at(XY[:, a], inv, Z[:, 1 + a] * Z[:, 0])
        for b in range(k): np.add.at(XX[:, a, b], inv, Z[:, 1 + a] * Z[:, 1 + b])
    ok = np.array([XX[:, a, a].sum() > 1e-9 * max(len(d), 1) for a in range(k)])      # a regressor that does not vary within the groups is left out (nan)
    def est(i):
        b = np.full(k, np.nan); b[ok] = np.linalg.lstsq(XX[i].sum(0)[np.ix_(ok, ok)], XY[i].sum(0)[ok], rcond=1e-10)[0]; return b
    e = est(np.arange(len(u))); bs = np.array([est(rng.integers(0, len(u), len(u))) for _ in range(B_)]); lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    return [[float(e[j]), float(lo[j]), float(hi[j])] for j in range(k)], int(len(u)), int(len(d))
def divergence(d, fe=('cog',), B_=2000):
    """excess of a family-draw against the log ratio of the RED spanned by its two classes (lred) and of the tree length per RED
    (lrr): slopes within the groups fe (fixed effects, i.e. over the draws of a family), bootstrap over families; the excess at
    equal RED spanned is the mean over families minus the slope times the mean lred"""
    d = d[np.isfinite(d.lred) & np.isfinite(d.lrr)]; g = d.groupby(list(fe))
    z = {c: (d[c] - g[c].transform('mean')).values for c in ('free', 'lred', 'lrr')}
    q = pd.DataFrame({'cog': d.cog.values, 'xx': z['lred'] ** 2, 'xy': z['lred'] * z['free'], 'xz': z['lred'] * z['lrr'], 'zz': z['lrr'] ** 2, 'zy': z['lrr'] * z['free']}).groupby('cog').sum()
    P = d.groupby('cog')[['free', 'lred', 'lrr']].mean().join(q); V = P[['free', 'lred', 'lrr', 'xx', 'xy', 'xz', 'zz', 'zy']].values
    def est(V):
        t = V.sum(0); m = V.mean(0); b1 = t[4] / t[3]; b2 = np.linalg.solve(np.array([[t[3], t[5]], [t[5], t[6]]]), np.array([t[4], t[7]]))
        return [b1, b2[0], b2[1], m[0] - b1 * m[1], m[0] - b2[0] * m[1]]
    e = est(V); bs = np.array([est(V[rng.integers(0, len(V), len(V))]) for _ in range(B_)]); lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    out = {k: [float(e[j]), float(lo[j]), float(hi[j])] for j, k in enumerate(('b_lred', 'b_lred_joint', 'b_lrr_joint', 'at_equal_red', 'at_equal_red_joint'))}
    out.update(fam=int(len(P)), family_draws=int(len(d)), free=float(P.free.mean()), lred=float(P.lred.mean()), lrr=float(P.lrr.mean()), sd_between=float(P.lred.std()),
               sd_within=float(np.sqrt(q.xx.sum() / max(len(d) - g.ngroups, 1))))
    near = d[d.lred.abs() < 0.05]
    out['near'] = dict(family_draws=int(len(near)), fam=int(near.cog.nunique()), lred=float(near.lred.mean()) if len(near) else float('nan'), free=ci(near.groupby('cog').free.mean()) if len(near) else [float('nan')] * 3)
    return out
def composition(d, runname, seeds):        # genomes drawn in the fitted family-draws: per class the covariates, per family the differences
    xs = []
    for sd in seeds:
        x = draws(runname(sd))[1]
        if x is not None: xs.append(x[x.cog.isin(set(d[d.seed == sd].cog))].assign(seed=sd))
    if not xs: return None, None, None
    X = pd.concat(xs).join(COV, on='acc'); X['ls'] = np.log(X.genome_size); comp = {}
    for cls in 'tm':
        y = X[X.cls == cls]; h = y.host_any.dropna()
        comp[cls] = dict(genomes=int(y.acc.nunique()), drawn=int(len(y)), covered=float(y.genome_size.notna().mean()), size=float(np.exp(y.ls.mean()) / 1e6),
                         gc=float(y.gc_percentage.mean()), mag=float(y.mag.mean()), host_known=float(y.host_any.notna().mean()),
                         host=float(h.mean()) if len(h) else float('nan'), T=float(y['T'].mean()), phyla=int(y.ph.nunique()))
    sh = {cls: X[X.cls == cls].ph.value_counts(normalize=True) for cls in 'tm'}
    top = [(ph, float(sh['t'].get(ph, 0.0)), float(sh['m'].get(ph, 0.0))) for ph in (sh['t'] + sh['m'].reindex(sh['t'].index).fillna(0)).sort_values(ascending=False).index[:6]]
    gq = X.groupby(['cog', 'seed', 'cls']).agg(ls=('ls', 'mean'), gc=('gc_percentage', 'mean'), mag=('mag', 'mean'), host=('host_any', 'mean')).unstack('cls')
    dq = pd.DataFrame({k: gq[c]['t'] - gq[c]['m'] for k, c in (('dls', 'ls'), ('dgc', 'gc'), ('dmag', 'mag'), ('dhost', 'host'))}).reset_index()
    return comp, top, d.merge(dq, on=['cog', 'seed'], how='left')

def ci(x, B_=4000):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2: return [float('nan')] * 3
    bs = x[rng.integers(0, len(x), (B_, len(x)))].mean(1)
    return [float(x.mean())] + [float(v) for v in np.percentile(bs, [2.5, 97.5])]
def se(x, B_=2000):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.std(x[rng.integers(0, len(x), (B_, len(x)))].mean(1))) if len(x) > 1 else float('nan')
def derive(d):
    d['free'] = d.iqfree_D_t - d.iqfree_D_m; d['lr'] = np.log(d.iqfree_len_t / d.iqfree_len_m); d['cnt'] = d.counts_t - d.counts_m
    d['red'] = d.red_D_t - d.red_D_m; d['lred'] = np.log(d.tred_t / d.tred_m); d['lrr'] = d.lr - d.lred
    return d[np.isfinite(d.free) & np.isfinite(d.lr)].copy()
def read_cat(name, strcols=('cog',)):
    f = os.path.join(CAT, name + '.tsv')
    if not os.path.exists(f) or os.path.getsize(f) == 0: return None
    d = pd.read_csv(f, sep='\t', dtype=str, keep_default_na=False); d = d[(d.cog != 'cog') & (d.cog != '')]
    for c in d.columns:
        if c not in strcols: d[c] = pd.to_numeric(d[c], errors='coerce')
    return d if len(d) else None
def axis_runs(names):
    ds = [x for x in (read_cat(n) for n in names) if x is not None]
    if not ds: return None
    d = pd.concat(ds, ignore_index=True); d['seed'] = d.seed.astype(int)
    return derive(d.drop_duplicates(['cog', 'seed'], keep='last'))
_DR = {}
def draws(name):                 # genomes of one run (one draw): per family the temperatures and phyla of both classes
    if name in _DR: return _DR[name]
    f = os.path.join(DRW, name + '.tsv')
    if not (os.path.exists(f) and os.path.exists(f + '.sum')): _DR[name] = (None, None); return _DR[name]
    x = pd.read_csv(f, sep='\t', header=None, names=['cog', 'cls', 'acc']); x['T'] = x.acc.map(TG); x['ph'] = x.acc.map(PH)
    assert x['T'].notna().all() and x['ph'].notna().all(), name
    out = {}
    for cls in 'tm':
        y = x[x.cls == cls]; gb = y.groupby('cog')
        out['T' + cls] = gb['T'].mean(); out['nph' + cls] = gb['ph'].nunique(); out['Tmin' + cls] = gb['T'].min(); out['Tmax' + cls] = gb['T'].max()
        for nm, dt in TMREL.items():
            tk = y['T'].values + dt + 273.15; y2 = y.assign(a=tk, b=tk * np.log(tk / 385.0) - tk); gb2 = y2.groupby('cog')
            out['A' + cls + nm] = gb2['a'].mean(); out['B' + cls + nm] = gb2['b'].mean()
    a = pd.DataFrame(out); a['nphany'] = x.groupby('cog')['ph'].nunique()
    s = pd.read_csv(f + '.sum', sep='\t').set_index('cog'); a = a.join(s[['n', 'tred_t', 'tred_m']].add_prefix('rp_'))
    _DR[name] = (a, x); return _DR[name]
def with_draws(d, runname, redcols=('tred_t', 'tred_m')):      # runname(seed) -> name of the replay; adds temperatures and the prediction
    parts, chk = [], [0, 0, 0, 0]
    for s, ds in d.groupby('seed'):
        a, _ = draws(runname(int(s))); ds = ds.copy()
        if a is not None:
            ds = ds.join(a, on='cog')
            for nm in TMREL:
                dA = ds['At' + nm] - ds['Am' + nm]; dB = ds['Bt' + nm] - ds['Bm' + nm]
                ds['pred_' + nm] = GAM * (16.8 * ds.L * dA + 62.0 * ds.L * dB) / 4184.0 / LN2
            ok = ((ds.rp_tred_t - ds[redcols[0]]).abs() < 2e-3) & ((ds.rp_tred_m - ds[redcols[1]]).abs() < 2e-3) & (ds.rp_n == ds.n)
            chk[0] += len(ds); chk[1] += int(ds.rp_n.isna().sum()); chk[2] += int(ok.sum())
        else: chk[3] += len(ds)
        parts.append(ds)
    return pd.concat(parts, ignore_index=True), chk
def fam(d):
    P = d.groupby('cog').mean(numeric_only=True); P['nd'] = d.groupby('cog').size(); return P
def col(P, c): return float(P[c].mean()) if c in P else float('nan')
def row(P, d=None, seeds=()):
    r = dict(fam=int(len(P)), draws=float(P.nd.mean()), n=col(P, 'n'), nphyla=col(P, 'nphyla'), npht=col(P, 'npht'), nphm=col(P, 'nphm'), L=col(P, 'L'),
             Tt=col(P, 'Tt'), Tm=col(P, 'Tm'), free=ci(P.free), se=se(P.free), median=float(P.free.median()), counts=ci(P.cnt), red=ci(P.red),
             len_ratio=float(np.exp(P.lr.mean())), len_ratio_red=float(np.exp(P.lrr.mean())), pred=col(P, 'pred_Tg+14'), pred_Tg=col(P, 'pred_Tg'), pred_Tg25=col(P, 'pred_Tg+25'))
    if d is not None: r['by_seed'] = [float(d[d.seed == s].groupby('cog').free.mean().mean()) for s in seeds]
    return r
def f3(v): return '%5.2f (%5.2f to %5.2f)' % tuple(v)
def joint(Ps, c='free', B_=4000):      # families x windows, window means, joint bootstrap over families
    W = pd.concat([P[c].rename(w) for w, P in Ps.items()], axis=1); V = W.values
    bs = np.array([np.nanmean(V[i], axis=0) for i in rng.integers(0, len(W), (B_, len(W)))]); return W, np.nanmean(V, axis=0), bs, np.cov(bs.T)
def gls(X, y, Ci):
    X = np.atleast_2d(X).T if np.ndim(X) == 1 else X; bb = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ y); r = y - X @ bb; return bb, float(r @ Ci @ r)
def linefit(x, y, bs, C):
    Ci = np.linalg.inv(C); X = np.c_[np.ones(len(x)), x]; bb, chi = gls(X, y, Ci); b2 = np.array([gls(X, s, Ci)[0] for s in bs[:2000]])
    return dict(slope=float(bb[1]), slope_ci=[float(v) for v in np.percentile(b2[:, 1], [2.5, 97.5])], zero=float(-bb[0] / bb[1]),
                zero_se=float(np.std(-b2[:, 0] / b2[:, 1])), chi2=chi, ratio=float(y[-1] / y[0]), ratio_ci=[float(v) for v in np.percentile(bs[:, -1] / bs[:, 0], [2.5, 97.5])])
KK = ['free', 'n', 'tred_t', 'tred_m', 'iqfree_D_t', 'iqfree_D_m', 'iqfree_ll_t', 'iqfree_ll_m', 'iqfree_len_t', 'iqfree_len_m']
def platform(j, sfx):            # family draws with the same genomes, fitted on Deigo and on the Mac (columns with the suffix sfx)
    s = j[(j.n == j['n' + sfx]) & ((j.tred_t - j['tred_t' + sfx]).abs() < 2e-3) & ((j.tred_m - j['tred_m' + sfx]).abs() < 2e-3) & j.free.notna() & j['free' + sfx].notna()]
    d = s.free - s['free' + sfx]; dD = np.r_[(s.iqfree_D_t - s['iqfree_D_t' + sfx]).values, (s.iqfree_D_m - s['iqfree_D_m' + sfx]).values]
    dl = np.r_[(s.iqfree_ll_t - s['iqfree_ll_t' + sfx]).values, (s.iqfree_ll_m - s['iqfree_ll_m' + sfx]).values]; big = np.abs(dD) > 0.5; nan = float('nan')
    return dict(pairs=int(len(s)), mean=float(d.mean()) if len(s) else nan, sd=float(d.std()) if len(s) > 1 else nan, maxabs=float(d.abs().max()) if len(s) else nan, over_05=int((d.abs() > 0.5).sum()),
                class_fits=int(len(dD)), class_over_05=int(big.sum()), deigo_higher=int((dl[big] > 0.005).sum()), mac_higher=int((dl[big] < -0.005).sum()),
                dll_over_05=float(np.abs(dl[big]).mean()) if big.any() else nan, dll_maxabs=float(np.abs(dl).max()) if len(dl) else nan)
def pfline(q, a='Deigo', b='the Mac'):
    return '%d family draws; excess %s - %s mean %+.3f, sd %.2f, max |.| %.2f bits, %d above 0.5 bits; of %d class fits %d differ by more than 0.5 bits (log-likelihood higher for %s in %d, for %s in %d; mean |difference| %.2f)' % (
        q['pairs'], a, b, q['mean'], q['sd'], q['maxabs'], q['over_05'], q['class_fits'], q['class_over_05'], a, q['deigo_higher'], b, q['mac_higher'], q['dll_over_05'])
def chkline(lab, chk):
    print('   replay check %s: %d family draws, %d not in the replay, %d with the same genomes (n and RED spanned by both classes), %d without replay' % (lab, chk[0], chk[1], chk[2], chk[3]))

# ---- the windows of the paper (at most 32 genomes per class, IQ-TREE 3.0.1): every draw of win_src.py (eight draws on Deigo), and the two draws fitted on the Mac
RAWM = {}
for w in WN:
    fs = [f for f in glob.glob(paths.OUT2_MAC + '/axisR_s7[12]001_o4_t%s/part_*.tsv' % w) if os.path.getsize(f) > 0]
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); RAWM[w] = derive(d[d.cog.notna()].copy())
RAW = {w: derive(win_src.raw(w).copy()) for w in WN}; SP = tuple(win_src.SEEDS)
P32 = {w: fam(RAW[w]) for w in WN}; PM = {w: fam(RAWM[w]) for w in WN}; TT = np.array([r['Tt'] for r in WJ['windows']])
WJ2 = json.load(open(paths.ANALYSIS + '/two_draws_20261203/windows.json')); TT2 = np.array([r['Tt'] for r in WJ2['windows']])     # the two draws 71001 and 72001 (jackknife)
assert list(WJ.get('seeds', S2)) == list(SP), 'analysis/windows.json is not from the draws of win_src.py: run analysis/windows.py first'
print('windows of the paper (n <= 32, source %s, draws %s): ' % (win_src.SRC, ', '.join(map(str, SP))) + '; '.join('%s %.2f (%d fam, %d family draws)' % (w, P32[w].free.mean(), len(P32[w]), len(RAW[w])) for w in WN))
print('the two draws fitted on the Mac (n <= 32): ' + '; '.join('%s %.2f (%d fam)' % (w, PM[w].free.mean(), len(PM[w])) for w in WN))
ck = [with_draws(RAW[w], lambda s, w=w: ('win_s%d_t%s' % (s, w)) if w != '70_200' else 'hot_o4_s%d' % s) for w in WN]
if all(c[1][3] == 0 for c in ck):
    Pc = [fam(c[0]) for c in ck]; OUT['replay_check'] = dict(rows=[c[1][0] for c in ck], same=[c[1][2] for c in ck], Tt=[float(P.Tt.mean()) for P in Pc], pred=[float(P['pred_Tg+14'].mean()) for P in Pc])
    print('replays of the draws of these windows: the same genomes in %s of %s family draws; T_t %s (windows.json %s); model %s (windows.json %s)' % (
        '/'.join(str(c[1][2]) for c in ck), '/'.join(str(c[1][0]) for c in ck), ' '.join('%.2f' % P.Tt.mean() for P in Pc), ' '.join('%.2f' % v for v in TT),
        ' '.join('%.2f' % P['pred_Tg+14'].mean() for P in Pc), ' '.join('%.2f' % v for v in WJ['fits']['Tg+14|drawn']['bits'])))
else: print('replays of the draws of these windows: not all present')

# ---- i) at most 14 genomes per class
N14 = {}
for w in WN:
    d = axis_runs(['n14_s%d_t%s' % (s, w) for s in S4])
    if d is not None: N14[w] = with_draws(d, lambda s, w=w: 'n14_s%d_t%s' % (s, w))
if N14:
    print('\n== i) windows with at most 14 genomes per class (four orders per phylum, IQ-TREE 3.0.1 on Deigo, draws %s)' % ', '.join(map(str, S4)))
    P14 = {w: fam(N14[w][0]) for w in N14}; OUT['n14'] = {'windows': {}}
    print('window  fam draws  n/class phyla(t) L   T_t   T_m  | excess mean (95%)       se  median | by draw                 | model | n<=32 all fam | common: n<=14, n<=32, difference (95%) | same draws, paired')
    for w in N14:
        d, chk = N14[w]; P = P14[w]; r = row(P, d, S4); cm = P.index.intersection(P32[w].index)
        r['n32'] = ci(P32[w].free); r['common'] = dict(fam=int(len(cm)), n14=float(P.free[cm].mean()), n32=float(P32[w].free[cm].mean()), diff=ci(P.free[cm] - P32[w].free[cm]))
        j = d.set_index(['cog', 'seed'])[KK].join(RAW[w].set_index(['cog', 'seed'])[KK], rsuffix='_32', how='inner')
        j['d'] = j.free - j.free_32; pd_ = j.groupby(level=0).d.mean(); r['paired'] = dict(pairs=int(len(j)), fam=int(len(pd_)), diff=ci(pd_)); r['platform'] = platform(j, '_32')
        jm = d.set_index(['cog', 'seed'])[KK].join(RAWM[w].set_index(['cog', 'seed'])[KK], rsuffix='_mac', how='inner'); r['platform_mac'] = platform(jm, '_mac')
        r['check'] = chk; OUT['n14']['windows'][w] = r
        print('%-7s %4d %.2f %6.1f %5.1f %6.1f %.2f %.2f | %s %.2f %5.2f | %s | %5.2f | %s | %3d: %5.2f %5.2f %s | %4d pairs %s' % (
            w, r['fam'], r['draws'], r['n'], r['npht'], r['L'], r['Tt'], r['Tm'], f3(r['free']), r['se'], r['median'], ' '.join('%5.2f' % v for v in r['by_seed']), r['pred'],
            f3(r['n32']), len(cm), r['common']['n14'], r['common']['n32'], f3(r['common']['diff']), r['paired']['pairs'], f3(r['paired']['diff'])))
    for w in N14:
        chkline(w, N14[w][1]); print('   %s, family draws with the same genomes in the runs with n <= 32: %s' % (w, pfline(OUT['n14']['windows'][w]['platform'], 'n <= 14', 'n <= 32')))
        print('   %s, the same genomes fitted on the Mac (draws 71001 and 72001): %s' % (w, pfline(OUT['n14']['windows'][w]['platform_mac'])))
    if len(N14) == 5:
        W, y, bs, C = joint(P14); x = np.array([col(P14[w], 'Tt') for w in WN]); x = x if np.isfinite(x).all() else TT
        L14 = linefit(x, y, bs, C); OUT['n14']['line'] = L14; OUT['n14']['line_x'] = [float(v) for v in x]
        W2, y2, bs2, C2 = joint(P32); L32 = linefit(TT, y2, bs2, C2); OUT['n14']['line_n32'] = L32
        for lab, L_ in (('n <= 14', L14), ('n <= 32', L32)):
            print('line, %-13s: slope %.3f bits/K (%.3f to %.3f), zero at %.1f C (se %.1f), chi2 %.1f (3 d.f.); hottest/coolest %.1f (%.1f to %.1f)' % (
                lab, L_['slope'], *L_['slope_ci'], L_['zero'], L_['zero_se'], L_['chi2'], L_['ratio'], *L_['ratio_ci']))
        tm = np.array([col(P14[w], 'Tm') for w in WN]); Tm_ = float(tm.mean()) if np.isfinite(tm).all() else WJ['prop']['Tm']
        bb, chi = gls(x - Tm_, y, np.linalg.inv(C)); OUT['n14']['prop'] = dict(slope=float(bb[0]), chi2=chi, Tm=Tm_)
        print('proportional to (T - %.1f): %.3f bits/K, chi2 %.1f (4 d.f.)' % (Tm_, bb[0], chi))
        common = set.intersection(*[set(P14[w].index) for w in WN]); cw = W.loc[sorted(common)]; OUT['n14']['common5'] = dict(fam=len(common), means=[float(v) for v in cw.mean().values])
        sl = np.array([np.polyfit(x, cw.values[i], 1)[0] for i in range(len(cw))]); OUT['n14']['within_slope'] = ci(sl)
        print('families fitted in all five windows (%d): %s; within-family slope %.3f (%.3f to %.3f) bits/K' % (len(common), ' '.join('%.2f' % v for v in cw.mean().values), *OUT['n14']['within_slope']))
        pr = np.array([P14[w]['pred_Tg+14'].mean() for w in WN]) if 'pred_Tg+14' in P14[WN[0]] else None
        if pr is not None:
            rr_ = y - pr; OUT['n14']['pred'] = [float(v) for v in pr]; OUT['n14']['chi2_069'] = float(rr_ @ np.linalg.inv(C) @ rr_)
            print('model (gamma 0.69, Tm = Tg + 14 K, genomes drawn): %s; chi2 %.1f (5 d.f.)' % (' '.join('%.2f' % v for v in pr), OUT['n14']['chi2_069']))
        print('tree length ratio (thermophiles/mesophiles), raw: %s; per RED: %s' % (' '.join('%.3f' % np.exp(P14[w].lr.mean()) for w in WN), ' '.join('%.3f' % np.exp(P14[w].lrr.mean()) for w in WN)))

# ---- ii) 70 C or above: orders per phylum x IQ-TREE version
HOT = {}
for o in (2, 4):
    for v in (2, 3):
        d = axis_runs(['hot_o%d_v%d_s%d' % (o, v, s) for s in S8])
        if d is not None: HOT[(o, v)] = with_draws(d, lambda s, o=o: 'hot_o%d_s%d' % (o, s))
if HOT:
    print('\n== ii) 70 C or above: two or four orders per phylum, IQ-TREE 2.3.6 (v2) or 3.0.1 (v3), on Deigo, draws %s' % ', '.join(map(str, S8)))
    PH_ = {k: fam(HOT[k][0]) for k in HOT}; OUT['hot'] = {'arms': {}}
    print('orders IQ-TREE  fam draws family-draws n/class phyla(t) L   T_t   T_m  | excess mean (95%)       se  median | pairs of draws          | counts | RED fit | len ratio, per RED | model')
    for (o, v) in sorted(HOT):
        d, chk = HOT[(o, v)]; P = PH_[(o, v)]; r = row(P, d, S8); r['family_draws'] = int(len(d)); r['check'] = chk
        r['by_pair'] = [float(d[d.seed.isin(S8[2 * k:2 * k + 2])].groupby('cog').free.mean().mean()) for k in range(4)]
        r['by_pair_fam'] = [int(d[d.seed.isin(S8[2 * k:2 * k + 2])].cog.nunique()) for k in range(4)]; OUT['hot']['arms']['o%d_v%d' % (o, v)] = r
        print('%d      %s  %4d %.2f %5d %6.1f %5.1f %6.1f %.2f %.2f | %s %.2f %5.2f | %s | %5.1f | %5.1f | %.3f %.3f | %5.2f' % (
            o, '2.3.6' if v == 2 else '3.0.1', r['fam'], r['draws'], r['family_draws'], r['n'], r['npht'], r['L'], r['Tt'], r['Tm'], f3(r['free']), r['se'], r['median'],
            ' '.join('%5.2f' % x for x in r['by_pair']), r['counts'][0], r['red'][0], r['len_ratio'], r['len_ratio_red'], r['pred']))
    for k in sorted(HOT): chkline('orders %d, v%d' % k, HOT[k][1])
    for (o, v) in sorted(HOT):
        d = HOT[(o, v)][0]; bd = [(s, float(d[d.seed == s].free.mean()), int((d.seed == s).sum())) for s in S8 if (d.seed == s).any()]; r = OUT['hot']['arms']['o%d_v%d' % (o, v)]
        a8 = PH_[(o, v)]; a8 = a8[a8.nd == len(S8)]; r['by_draw'] = bd; r['sd_draws'] = float(np.std([m for _, m, _ in bd], ddof=1)) if len(bd) > 1 else float('nan'); r['all_draws'] = dict(fam=int(len(a8)), free=ci(a8.free))
        print('   orders %d, v%d by draw (families): %s; sd over draws %.2f; families fitted in all %d draws: %d, %s' % (o, v, ' '.join('%.2f (%d)' % (m, n_) for _, m, n_ in bd), r['sd_draws'], len(S8), len(a8), f3(r['all_draws']['free'])))
    kk = KK; OUT['hot']['versions'] = {}
    for o in (2, 4):
        if (o, 2) in HOT and (o, 3) in HOT:
            j = HOT[(o, 2)][0].set_index(['cog', 'seed'])[kk].join(HOT[(o, 3)][0].set_index(['cog', 'seed'])[kk], rsuffix='_3', how='inner'); dd = (j.free - j.free_3).abs()
            dc = np.maximum((j.iqfree_D_t - j.iqfree_D_t_3).abs(), (j.iqfree_D_m - j.iqfree_D_m_3).abs())
            OUT['hot']['versions']['o%d' % o] = dict(pairs=int(len(j)), same_n=int((j.n == j.n_3).sum()), maxabs=float(dd.max()), maxabs_class=float(dc.max()), over_001=int((dd > 0.01).sum()), mean=float((j.free - j.free_3).mean()))
            print('versions, %d orders: %d family draws fitted by both (same n in %d); excess 2.3.6 - 3.0.1: mean %+.4f, max |.| %.3f bits (per class %.3f), %d above 0.01 bits' % (
                o, len(j), (j.n == j.n_3).sum(), (j.free - j.free_3).mean(), dd.max(), dc.max(), (dd > 0.01).sum()))
    OUT['hot']['orders'] = {}
    for v in (2, 3):
        if (2, v) in HOT and (4, v) in HOT:
            a, b = PH_[(2, v)], PH_[(4, v)]; cm = a.index.intersection(b.index); only4 = b.index.difference(a.index); only2 = a.index.difference(b.index)
            q = dict(common=int(len(cm)), o2=float(a.free[cm].mean()), o4=float(b.free[cm].mean()), diff=ci(b.free[cm] - a.free[cm]), only4=int(len(only4)), only4_mean=float(b.free[only4].mean()) if len(only4) else float('nan'),
                     only2=int(len(only2)), n2=float(a.n[cm].mean()), n4=float(b.n[cm].mean())); OUT['hot']['orders']['v%d' % v] = q
            print('orders, IQ-TREE v%d: %d families in both: two orders %.2f (n %.1f), four orders %.2f (n %.1f), four - two %s; %d families only with four orders: %.2f; only with two: %d' % (
                v, q['common'], q['o2'], q['n2'], q['o4'], q['n4'], f3(q['diff']), q['only4'], q['only4_mean'], q['only2']))
    if (4, 3) in HOT:                # four orders, 3.0.1, draws 71001 and 72001: the run on the Mac
        d = HOT[(4, 3)][0]; d = d[d.seed.isin(S2)]; j = d.set_index(['cog', 'seed'])[KK].join(RAWM['70_200'].set_index(['cog', 'seed'])[KK], rsuffix='_mac', how='outer')
        both = j[j.free.notna() & j.free_mac.notna()]; e = ci(fam(d).free) if len(d) else [float('nan')] * 3; q = platform(both, '_mac')
        OUT['hot']['mac'] = dict(deigo_rows=int(j.free.notna().sum()), mac_rows=int(j.free_mac.notna().sum()), both=int(len(both)), platform=q, deigo=e, deigo_fam=int(d.cog.nunique()), mac=ci(PM['70_200'].free), mac_fam=int(len(PM['70_200'])))
        print('Mac run repeated on Deigo (four orders, 3.0.1, draws 71001 and 72001): %d family draws on Deigo, %d on the Mac, %d in both; the same genomes: %s' % (j.free.notna().sum(), j.free_mac.notna().sum(), len(both), pfline(q)))
        print('   window: Deigo %s (%d fam), Mac %s (%d fam)' % (f3(e), d.cog.nunique(), f3(OUT['hot']['mac']['mac']), OUT['hot']['mac']['mac_fam']))
        P8 = dict(P32); P8['70_200'] = fam(HOT[(4, 3)][0]); W8, y8, bs8, C8 = joint(P8); x8 = TT.copy(); t8 = col(P8['70_200'], 'Tt'); x8[4] = t8 if np.isfinite(t8) else TT[4]
        L8 = linefit(x8, y8, bs8, C8); bb8, chi8 = gls(x8 - WJ['prop']['Tm'], y8, np.linalg.inv(C8)); OUT['hot']['line8'] = dict(L8, y=[float(v) for v in y8], x=[float(v) for v in x8], prop_slope=float(bb8[0]), prop_chi2=chi8)
        print('line through the windows of the paper (n <= 32, every draw) (%s): slope %.3f bits/K (%.3f to %.3f), zero at %.1f C (se %.1f), chi2 %.1f (3 d.f.); hottest/coolest %.1f (%.1f to %.1f); proportional to (T - %.1f): %.3f bits/K, chi2 %.1f (4 d.f.)' % (
            ' '.join('%.2f' % v for v in y8), L8['slope'], *L8['slope_ci'], L8['zero'], L8['zero_se'], L8['chi2'], L8['ratio'], *L8['ratio_ci'], WJ['prop']['Tm'], bb8[0], chi8))
    old = axis_runs(['old_o2_v2_s7501', 'old_o2_v2_s8501'])
    if old is not None:
        Po = fam(old); OUT['hot']['old'] = dict(fam=int(len(Po)), free=ci(Po.free), n=float(Po.n.mean()))
        print('earlier run on Deigo (two orders, 2.3.6, draws 7501 and 8501): %s, %d families, n %.1f' % (f3(OUT['hot']['old']['free']), len(Po), Po.n.mean()))

# ---- the two draws fitted on the Mac against the same draws on Deigo (the same genomes, IQ-TREE 3.0.1 on both)
if win_src.SRC == 'deigo8':
    OUT['mac_deigo'] = {}; print('\n== the draws 71001 and 72001 on Deigo against the fits of the same draws on the Mac (n <= 32)')
    for w in WN:
        d = RAW[w][RAW[w].seed.isin(S2)]; j = d.set_index(['cog', 'seed'])[KK].join(RAWM[w].set_index(['cog', 'seed'])[KK], rsuffix='_mac', how='outer')
        both = j[j.free.notna() & j.free_mac.notna()]; q = platform(both, '_mac')
        OUT['mac_deigo'][w] = dict(deigo_rows=int(j.free.notna().sum()), mac_rows=int(j.free_mac.notna().sum()), both=int(len(both)), platform=q, deigo=float(fam(d).free.mean()), deigo_fam=int(d.cog.nunique()),
                                   mac=float(PM[w].free.mean()), mac_fam=int(len(PM[w])))
        print('%-7s %d family draws on Deigo, %d on the Mac, %d in both; window mean %.2f (Deigo, %d fam) against %.2f (Mac, %d fam); the same genomes: %s' % (
            w, j.free.notna().sum(), j.free_mac.notna().sum(), len(both), fam(d).free.mean(), d.cog.nunique(), PM[w].free.mean(), len(PM[w]), pfline(q)))

# ---- iii) jackknife over phyla for the windows
rng = np.random.default_rng(3)   # own generator: the intervals of this section do not depend on the data of the sections before it
JK = {}
for w in WN:
    ds = [x for x in (read_cat('jack_s%d_t%s' % (s, w), strcols=('cog', 'jack')) for s in S2) if x is not None]
    if ds: d = pd.concat(ds, ignore_index=True); d['seed'] = d.seed.astype(int); JK[w] = d.drop_duplicates(['cog', 'seed'], keep='last')
def jk_se(v): v = np.asarray(v, float); g_ = len(v); return float(np.sqrt((g_ - 1) / g_ * ((v - v.mean()) ** 2).sum()))
if JK:
    print('\n== iii) jackknife over phyla for the windows (four orders, n <= 32, IQ-TREE 3.0.1 on Deigo, draws 71001 and 72001; a phylum is removed from both classes and both are fitted again)')
    OUT['jack'] = {'windows': {}}; ST = ('dD', 'lr', 'lrr'); WH = {}; REM = {}; NOREM = {}; PRES = {}
    for w in JK:
        d = JK[w]; idx = pd.MultiIndex.from_frame(d[['cog', 'seed']]); wh = pd.DataFrame({'dD': (d.D_t - d.D_m).values, 'lr': np.log(d.len_t / d.len_m).values}, index=idx)
        wh['lrr'] = wh.lr - np.log(d.red_t / d.red_m).values; rem = {s: {} for s in ST}; pres = {}; chk = [0, 0, 0, 0]
        for sd in sorted(set(d.seed)):
            a, x = draws(('win_s%d_t%s' % (sd, w)) if w != '70_200' else 'hot_o4_s%d' % sd)
            if x is None: chk[3] += int((d.seed == sd).sum()); continue
            for c, s_ in x.groupby('cog')['ph']: pres[(c, sd)] = set(s_)
            dd = d[d.seed == sd].join(a, on='cog'); ok = ((dd.rp_tred_t - dd.red_t).abs() < 2e-3) & ((dd.rp_tred_m - dd.red_m).abs() < 2e-3) & (dd.rp_n == dd.n)
            chk[0] += len(dd); chk[1] += int(dd.rp_n.isna().sum()); chk[2] += int(ok.sum())
        for r_ in d.itertuples():
            k = (r_.cog, r_.seed)
            for e in str(r_.jack).split(';'):
                if ':' not in e: continue
                q = e.split(':'); v = [float(z) for z in q[1:7]]; l_ = np.log(v[2] / v[3])
                rem['dD'].setdefault(q[0], {})[k] = v[0] - v[1]; rem['lr'].setdefault(q[0], {})[k] = l_; rem['lrr'].setdefault(q[0], {})[k] = l_ - np.log(v[4] / v[5])
        norem = {}; bad = 0
        for k in idx:
            got = {p for p in rem['dD'] if k in rem['dD'][p]}
            if k in pres: bad += len(got - pres[k]); norem[k] = pres[k] - got
            else: norem[k] = set()
        WH[w] = wh; REM[w] = rem; NOREM[w] = norem; PRES[w] = pres; OUT['jack']['windows'][w] = dict(check=chk, removed_not_in_replay=bad)
        chkline(w, chk)
        if bad: print('   WARNING %s: %d removed phyla are not among the phyla of the replayed sample' % (w, bad))
    G = sorted(set().union(*[set(REM[w]['dD']) for w in JK]) | set().union(*[set().union(*NOREM[w].values()) for w in JK if NOREM[w]]))
    def theta(w, st, drop):          # theta with each phylum of G removed: mean over families of the mean over draws
        wh = WH[w][st]; M = pd.DataFrame(np.repeat(wh.values[:, None], len(G), 1), index=wh.index, columns=G)
        for p, dct in REM[w][st].items(): M.loc[list(dct.keys()), p] = list(dct.values())
        if drop:
            for k, ps in NOREM[w].items():
                for p in ps: M.at[k, p] = np.nan
        return M.groupby(level=0).mean().mean()
    TH = {(w, st, dr): theta(w, st, dr) for w in JK for st in ST for dr in (False, True)}
    print('phyla removed or present in any window: %d' % len(G)); OUT['jack']['phyla'] = len(G)
    print('window  fam   family-draws phyla | excess  se families  se phyla (kept / dropped)  both in quadrature, excess +- 1.96 se  range without one phylum | cannot be removed: family-draws (share), phylum-family-draws | largest shifts')
    for w in JK:
        wh = WH[w]; Pw = wh.groupby(level=0).mean(); th = float(Pw.dD.mean()); a_ = TH[(w, 'dD', False)]; b_ = TH[(w, 'dD', True)]
        gw = sorted(set(REM[w]['dD']) | (set().union(*NOREM[w].values()) if NOREM[w] else set())); nn = sum(1 for k in NOREM[w] if NOREM[w][k]); np_ = sum(len(v) for v in NOREM[w].values())
        sh = (a_ - th).reindex(gw); top = sh.abs().sort_values(ascending=False).index[:3]
        r = dict(fam=int(len(Pw)), family_draws=int(len(wh)), phyla=len(gw), theta=th, se_fam=se(Pw.dD), se_phyla=jk_se(a_[gw]), se_phyla_drop=jk_se(b_[gw]), min=float(a_[gw].min()), max=float(a_[gw].max()),
                 not_removable_draws=nn, not_removable=np_, top=[(p, float(sh[p])) for p in top], shifts={str(p): float(sh[p]) for p in sh.index}, len_ratio_red=float(np.exp(Pw.lrr.mean())), se_lrr_fam=se(Pw.lrr), se_lrr_phyla=jk_se(TH[(w, 'lrr', False)][gw]),
                 len_ratio=float(np.exp(Pw.lr.mean())), se_lr_phyla=jk_se(TH[(w, 'lr', False)][gw]))
        r['se_both'] = float(np.hypot(r['se_fam'], r['se_phyla'])); OUT['jack']['windows'][w].update(r)
        print('%-7s %4d %5d %3d | %5.2f  %.2f  %.2f / %.2f  %.2f, %5.2f to %5.2f  %5.2f to %5.2f | %d (%.2f), %d | %s' % (w, r['fam'], r['family_draws'], r['phyla'], th, r['se_fam'], r['se_phyla'], r['se_phyla_drop'], r['se_both'],
              th - 1.96 * r['se_both'], th + 1.96 * r['se_both'], r['min'], r['max'], nn, nn / max(len(wh), 1), np_, '; '.join('%s %+.2f' % (p, sh[p]) for p in top)))
    for w in JK:
        r = OUT['jack']['windows'][w]; print('   %s tree length ratio per RED %.3f (log: se families %.3f, se phyla %.3f); raw %.3f (se phyla of the log %.3f)' % (w, r['len_ratio_red'], r['se_lrr_fam'], r['se_lrr_phyla'], r['len_ratio'], r['se_lr_phyla']))
    for w in JK:                     # whole samples against the Mac
        j = WH[w][['dD']].join(RAWM[w].set_index(['cog', 'seed'])[['free']], how='left'); dd = (j.dD - j.free).dropna()
        OUT['jack']['windows'][w]['mac'] = dict(both=int(len(dd)), missing=int(j.free.isna().sum()), mean=float(dd.mean()), maxabs=float(dd.abs().max()), mac_rows=int(len(RAWM[w])))
        print('   %s whole samples, Deigo - Mac: %d family draws (%d on the Mac, %d not on the Mac), mean %+.3f, max |.| %.2f bits' % (w, len(dd), len(RAWM[w]), j.free.isna().sum(), dd.mean(), dd.abs().max()))
        j8 = WH[w][['dD']].join(RAW[w].set_index(['cog', 'seed'])[['free']], how='left'); d8 = (j8.dD - j8.free).dropna()
        OUT['jack']['windows'][w]['deigo'] = dict(both=int(len(d8)), missing=int(j8.free.isna().sum()), mean=float(d8.mean()), maxabs=float(d8.abs().max()))
        print('   %s whole samples, jackknife run - window run on Deigo (the same draws): %d family draws (%d not in the window run), mean %+.4f, max |.| %.3f bits' % (w, len(d8), j8.free.isna().sum(), d8.mean(), d8.abs().max()))
    if len(JK) == 5:
        Pj = {w: WH[w].groupby(level=0).mean().rename(columns={'dD': 'free'}) for w in WN}; W, y, bs, C = joint(Pj); Ci = np.linalg.inv(C); X = np.c_[np.ones(5), TT2]
        Lw = linefit(TT2, y, bs, C); OUT['jack']['line'] = Lw
        def stats(v): bb = gls(X, np.asarray(v, float), Ci)[0]; return dict(diff=v[4] - v[0], ratio=v[4] / v[0], slope=bb[1], zero=-bb[0] / bb[1])
        full = stats(y); OUT['jack']['joint'] = {}
        for dr, lab in ((False, 'kept'), (True, 'dropped')):
            S_ = pd.DataFrame([stats([TH[(w, 'dD', dr)][p] for w in WN]) for p in G], index=G); q = {k: jk_se(S_[k]) for k in S_}; OUT['jack']['joint'][lab] = q
            print('joint, families that cannot lose a phylum %s: hottest - coolest %.2f (se phyla %.2f; families %.2f), ratio %.1f (se %.1f), slope %.3f bits/K (se phyla %.3f; families %.3f), zero at %.1f C (se phyla %.1f; families %.1f)' % (
                lab, full['diff'], q['diff'], float(np.std(bs[:, 4] - bs[:, 0])), full['ratio'], q['ratio'], full['slope'], q['slope'], (Lw['slope_ci'][1] - Lw['slope_ci'][0]) / 3.92, full['zero'], q['zero'], Lw['zero_se']))
            if not dr:
                for k in ('diff', 'slope'):
                    sh = S_[k] - full[k]; top = sh.abs().sort_values(ascending=False).index[:4]; print('   largest shifts of %s: %s' % (k, '; '.join('%s %+.3f' % (p, sh[p]) for p in top)))
                OUT['jack']['joint']['range'] = {k: [float(S_[k].min()), float(S_[k].max())] for k in S_}
                print('   without one phylum: hottest - coolest %.2f to %.2f, slope %.3f to %.3f, zero %.1f to %.1f C' % (S_['diff'].min(), S_['diff'].max(), S_.slope.min(), S_.slope.max(), S_.zero.min(), S_.zero.max()))
        dl = pd.Series([TH[(WN[4], 'lrr', False)][p] - TH[(WN[0], 'lrr', False)][p] for p in G], index=G); fl = float(Pj[WN[4]].lrr.mean() - Pj[WN[0]].lrr.mean())
        OUT['jack']['lrr_hot_minus_cool'] = dict(value=fl, se_phyla=jk_se(dl)); print('log tree length ratio per RED, hottest - coolest: %+.3f (se phyla %.3f)' % (fl, jk_se(dl)))
        OUT['jack']['full'] = {k: float(v) for k, v in full.items()}

    for w in JK:                     # the estimate of the paper (every draw of win_src.py) with the standard error over phyla of the jackknife (two draws)
        r = OUT['jack']['windows'][w]; e8 = float(P32[w].free.mean()); s8 = se(P32[w].free); b8 = float(np.hypot(s8, r['se_phyla'])); r['paper'] = dict(excess=e8, se_fam=s8, se_both=b8, lo=e8 - 1.96 * b8, hi=e8 + 1.96 * b8)
        print('   %s every draw (%d): excess %.2f, se families %.2f, with the se over phyla of the jackknife %.2f: %.2f to %.2f' % (w, len(SP), e8, s8, b8, e8 - 1.96 * b8, e8 + 1.96 * b8))
# ---- iv) mesophiles of 33 to 38 C against mesophiles of 20 to 27 C
rng = np.random.default_rng(4)   # own generator: the intervals of this section do not depend on the data of the sections before it
ME = {}
for arm in ('meso', 'mesofree', 'mesobal', 'mesomatch'):
    d = axis_runs(['%s_s%d' % (arm, s) for s in S8])
    if d is not None: ME[arm] = with_draws(d, lambda s, arm=arm: '%s_s%d' % (arm, s))
if ME:
    print('\n== iv) mesophiles of 33 to 38 C (class t) against mesophiles of 20 to 27 C (class m), four orders, IQ-TREE 3.0.1 on Deigo, draws %s' % ', '.join(map(str, S8)))
    OUT['meso'] = {}; c = WJ['control']
    print('arms: meso all genomes; mesofree genomes labeled free-living; mesobal all genomes, the same numbers of orders per phylum and of genomes per order in the two classes; mesomatch as mesobal, of 256 draws of a family the one in which the two classes span the most similar RED')
    print('arm       fam draws family-draws n/class phyla(t,m) L   T_warm T_cool | excess mean (95%)       se  median | pairs of draws          | counts (95%)            | RED fit (95%)           | len ratio, per RED | model Tg+14 (Tg, Tg+25)')
    for arm in ME:
        d, chk = ME[arm]; P = fam(d); r = row(P, d, S8); r['family_draws'] = int(len(d)); r['check'] = chk
        r['by_pair'] = [float(d[d.seed.isin(S8[2 * k:2 * k + 2])].groupby('cog').free.mean().mean()) for k in range(4)]
        r['T_range'] = [col(P, 'Tmint'), col(P, 'Tmaxt'), col(P, 'Tminm'), col(P, 'Tmaxm')]
        if 'pred_Tg+14' in P: r['minus_model'] = ci(P.free - P['pred_Tg+14'])
        r['lr_ci'] = [float(np.exp(v)) for v in ci(P.lr)]; r['lrr_ci'] = [float(np.exp(v)) for v in ci(P.lrr)]; OUT['meso'][arm] = r
        print('%-9s %4d %.2f %5d %6.1f %4.1f %4.1f %6.1f %.2f %.2f | %s %.2f %5.2f | %s | %s | %s | %.3f %.3f | %.2f (%.2f, %.2f)' % (
            arm, r['fam'], r['draws'], r['family_draws'], r['n'], r['npht'], r['nphm'], r['L'], r['Tt'], r['Tm'], f3(r['free']), r['se'], r['median'], ' '.join('%5.2f' % x for x in r['by_pair']),
            f3(r['counts']), f3(r['red']), r['len_ratio'], r['len_ratio_red'], r['pred'], r['pred_Tg'], r['pred_Tg25']))
        chkline(arm, chk)
        print('   %s: growth temperatures drawn, mean of the lowest and highest per family: warm %.1f to %.1f, cool %.1f to %.1f C; excess - model %s; tree length ratio warm/cool %.3f (%.3f to %.3f), per RED %.3f (%.3f to %.3f)' % (
            arm, *r['T_range'], f3(r.get('minus_model', [float('nan')] * 3)), *r['lr_ci'], *r['lrr_ci']))
    for arm in ME:
        d = ME[arm][0]; comp, top, dd = composition(d, lambda sd, arm=arm: '%s_s%d' % (arm, sd), S8)
        if comp is None: print('   %s: no replays, composition of the classes not available' % arm); continue
        r = OUT['meso'][arm]; r['composition'] = comp; r['top_phyla'] = top
        for cls, lab in (('t', 'warm'), ('m', 'cool')):
            q = comp[cls]; print('   %s, %s class: %d genomes (%d drawn, %.3f with covariates), %.1f C, genome size %.2f Mb (geometric mean), GC %.1f%%, metagenome-assembled %.2f, host associated %.2f of the %.2f labeled, %d phyla' % (
                arm, lab, q['genomes'], q['drawn'], q['covered'], q['T'], q['size'], q['gc'], q['mag'], q['host'], q['host_known'], q['phyla']))
        print('   %s, phyla by share of the genomes drawn (warm, cool): ' % arm + '; '.join('%s %.2f %.2f' % t_ for t_ in top))
        Pq = dd.groupby('cog')[['free', 'cnt', 'lr', 'lred', 'dls', 'dgc', 'dmag', 'dhost']].mean()
        r['class_differences'] = {k: ci(Pq[k].dropna()) for k in ('lr', 'lred', 'dls', 'dgc', 'dmag', 'dhost')}
        print('   %s, warm - cool per family: log tree length %s; log RED spanned %s; log genome size %s; GC (points) %s; metagenome-assembled share %s; host-associated share %s' % (
            (arm,) + tuple(f3(r['class_differences'][k]) for k in ('lr', 'lred', 'dls', 'dgc', 'dmag', 'dhost'))))
        r['ols'] = {}
        for nm, xc in (('tree length', ['lr']), ('genome size', ['dls']), ('tree length and genome size', ['lr', 'dls']), ('tree length, genome size, GC, metagenome-assembled share', ['lr', 'dls', 'dgc', 'dmag']),
                       ('the same and host-associated share', ['lr', 'dls', 'dgc', 'dmag', 'dhost'])):
            nq, b = ols(Pq, 'free', xc); r['ols'][nm] = dict(n=nq, x=xc, coef=b)
            print('   %s, excess on %s (%d families): at equal classes %s; coefficients %s' % (arm, nm, nq, f3(b[0]), '; '.join('%s %s' % (x_, f3(b_)) for x_, b_ in zip(xc, b[1:]))))
    for arm in ME:
        dv = divergence(ME[arm][0]); OUT['meso'][arm]['divergence'] = dv
        print('   %s, excess against the RED spanned by the two classes (log ratio warm/cool %+.3f; sd between families %.3f, within families over the draws %.3f): within families %s bits per unit, at equal RED spanned %s; with the tree length per RED in the fit %s and %s, at equal RED spanned %s; family-draws with the two classes within 5%% in RED spanned: %d (%d families, log ratio %+.3f), excess %s' % (
            arm, dv['lred'], dv['sd_between'], dv['sd_within'], f3(dv['b_lred']), f3(dv['at_equal_red']), f3(dv['b_lred_joint']), f3(dv['b_lrr_joint']), f3(dv['at_equal_red_joint']),
            dv['near']['family_draws'], dv['near']['fam'], dv['near']['lred'], f3(dv['near']['free'])))
    for arm in ME:                # the sample size: n is the same in the two classes of a draw; information of ONE class on the RED its sample spans and log n
        d = ME[arm][0].copy(); d['ln'] = np.log(d.n); r = OUT['meso'][arm]; pc = {}
        for c_, lab in (('t', 'warm'), ('m', 'cool')):
            d['lred_' + c_] = np.log(d['tred_' + c_])
            for y_, yl in (('iqfree_D_' + c_, 'fit'), ('counts_' + c_, 'counts')): pc[lab + ' ' + yl], nf, nr = fefit(d, y_, ['lred_' + c_, 'ln'])
        pc['excess'], nf, nr = fefit(d, 'free', ['lred', 'ln']); pc['excess by class'], _, _ = fefit(d, 'free', ['lred_t', 'lred_m', 'ln']); r['per_class'] = pc
        print('   %s, within families over the draws (%d families, %d family-draws; n %.1f, sd within families %.2f), coefficients of the log RED spanned and of log n: information of the warm class %s and %s, of the cool class %s and %s; counts warm %s and %s, cool %s and %s; excess on the log ratio of the RED spanned %s and log n %s; excess on the log RED of the warm class %s, of the cool class %s, log n %s' % (
            (arm, nf, nr, d.n.mean(), np.sqrt(((d.n - d.groupby('cog').n.transform('mean')) ** 2).mean())) + tuple(f3(x) for k_ in ('warm fit', 'cool fit', 'warm counts', 'cool counts', 'excess', 'excess by class') for x in pc[k_])))
    AR = [a_ for a_ in ('meso', 'mesobal', 'mesomatch') if a_ in ME]
    if len(AR) > 1:               # the arms differ in the RED spanned by design: the same families across the arms
        Pm = {a_: fam(ME[a_][0]) for a_ in AR}; cm = Pm[AR[0]].index
        for a_ in AR[1:]: cm = cm.intersection(Pm[a_].index)
        ra = dict(arms=AR, n=int(len(cm)), lred={a_: ci(Pm[a_].lred.loc[cm]) for a_ in AR}, free={a_: ci(Pm[a_].free.loc[cm]) for a_ in AR}, cnt={a_: ci(Pm[a_].cnt.loc[cm]) for a_ in AR},
                  red={a_: ci(Pm[a_].red.loc[cm]) for a_ in AR}, lrr={a_: ci(Pm[a_].lrr.loc[cm]) for a_ in AR}, n_class={a_: float(Pm[a_].n.loc[cm].mean()) for a_ in AR})
        print('   the arms on the %d families fitted in all of them (log ratio of the RED spanned warm/cool | excess | counts | RED fit | log tree length ratio per RED | genomes per class):' % len(cm))
        for a_ in AR: print('      %-9s %+.3f | %s | %s | %s | %+.3f | %.1f' % (a_, ra['lred'][a_][0], f3(ra['free'][a_]), f3(ra['cnt'][a_]), f3(ra['red'][a_]), ra['lrr'][a_][0], ra['n_class'][a_]))
        ra['diff'] = {a_: dict(free=ci(Pm[a_].free.loc[cm] - Pm[AR[0]].free.loc[cm]), lred=float((Pm[a_].lred.loc[cm] - Pm[AR[0]].lred.loc[cm]).mean())) for a_ in AR[1:]}
        for a_ in AR[1:]: print('      %s - %s: excess %s for a log ratio lower by %.3f, i.e. %.1f bits per unit' % (a_, AR[0], f3(ra['diff'][a_]['free']), -ra['diff'][a_]['lred'], ra['diff'][a_]['free'][0] / ra['diff'][a_]['lred']))
        Q = pd.concat([Pm[a_].loc[cm, ['free', 'lred', 'lrr']].assign(cog=cm.values) for a_ in AR], ignore_index=True); dq = divergence(Q); ra['between_arms'] = dq
        A_ = pd.concat([ME[a_][0][['cog', 'free', 'lred', 'lrr']] for a_ in AR], ignore_index=True); A_ = A_[A_.cog.isin(cm)]; da = divergence(A_); ra['pooled'] = da; OUT['meso']['arms'] = ra
        print('      between the arms within families (%d arm means per family): %s bits per unit of the log ratio, excess at equal RED spanned %s; all family-draws of the arms within families (%d): %s bits per unit, at equal RED spanned %s' % (
            len(AR), f3(dq['b_lred']), f3(dq['at_equal_red']), da['family_draws'], f3(da['b_lred']), f3(da['at_equal_red'])))
    for other, lab in (('mesofree', 'free-living only'), ('mesobal', 'balanced'), ('mesomatch', 'matched')):
        if 'meso' in ME and other in ME:
            Pa, Pb = fam(ME['meso'][0]), fam(ME[other][0]); cm = Pa.index.intersection(Pb.index)
            if len(cm) > 5:
                OUT['meso']['common_' + other] = dict(n=int(len(cm)), meso=ci(Pa.free.loc[cm]), other=ci(Pb.free.loc[cm]), diff=ci(Pb.free.loc[cm] - Pa.free.loc[cm]))
                print('   families in meso and %s (%d): all genomes %s, %s %s, difference %s' % (other, len(cm), f3(OUT['meso']['common_' + other]['meso']), lab, f3(OUT['meso']['common_' + other]['other']), f3(OUT['meso']['common_' + other]['diff'])))
    print('control of windows.json (two samples of mesophiles of 20 to 40 C): %s, %d families' % (f3(c['free']), c['fam']))
# ---- v) the excess of a family-draw against the divergence (RED) spanned by its two classes
rng = np.random.default_rng(5)   # own generator: the intervals of this section do not depend on the data of the sections before it
SETS = [('windows, n <= 32, %s' % w, RAW[w], ('cog',)) for w in WN] + [('windows, n <= 14, %s' % w, N14[w][0], ('cog',)) for w in WN if w in N14]
if N14: SETS.append(('windows, n <= 14, all (within family and window)', pd.concat([N14[w][0].assign(win=w) for w in N14], ignore_index=True), ('cog', 'win')))
SETS += [('70 C or above, %d orders' % o, HOT[(o, 3)][0], ('cog',)) for o in (2, 4) if (o, 3) in HOT] + [(arm, ME[arm][0], ('cog',)) for arm in ME]
print('\n== v) excess against the RED spanned by the two classes (lred = log ratio of the RED spanned, thermophiles/mesophiles or warm/cool; lrr = log ratio of the tree length per RED): slopes within families over the draws, bootstrap over families')
print('set                                               fam  family-draws  mean lred (sd within)  mean lrr | excess | bits per unit lred (95%)  | jointly: lred, lrr                                   | excess at equal RED spanned')
OUT['divergence'] = {}
for nm, d, fe in SETS:
    dv = divergence(d, fe); OUT['divergence'][nm] = dv
    print('%-48s %4d  %6d        %+.3f (%.3f)        %+.3f   | %6.2f | %s | %s, %s | %s' % (nm, dv['fam'], dv['family_draws'], dv['lred'], dv['sd_within'], dv['lrr'], dv['free'], f3(dv['b_lred']), f3(dv['b_lred_joint']), f3(dv['b_lrr_joint']),
                                                                                             f3(dv['at_equal_red']) if len(fe) == 1 else ''))
json.dump(OUT, open(os.environ.get('WIN4_JSON', paths.ANALYSIS + '/win4.json'), 'w'), indent=1)

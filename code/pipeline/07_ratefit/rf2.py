#!/usr/bin/env python3
"""ratefit, version 2: rate of substitution against stationary site profiles, for two classes of lineages.
Per class c: a fixed time tree; each site draws a profile k from a shared bank (P_k, weights w_c) and a rate category g
(discrete gamma, 4 categories, shape shared by the classes). Substitution model per profile, either
  F81: events at rate mu_c r_g, landing on b with probability P_k(b), or
  LG:  q_ab = mu_c r_g s_ab P_k(b) / c0, s the LG exchangeabilities (PAML lg.dat), c0 the rate under the background
       composition of the bank, so that mu is close to substitutions per site per time unit there.
In both a sharper profile gives fewer visible substitutions at the same mu; mu_c is the rate, w_c the stationary
profiles. Maximum likelihood: EM for the weights, bounded 1-d searches for log mu_c and the gamma shape, alternated.
Stationary information per domain: D_c = L sum_k w_ck KL(P_k || phi_c), phi_c the composition of the class sample.
Time trees: RED (GTDB bac120 tree, branch lengths in relative evolutionary divergence), or CHRONO (the Figure 3 time
tree of Davin et al. 2025, Science, in Myr; each sampled genome stands in for its nearest chronogram genome in the GTDB
tree and is kept only if the clade joining the two contains no other sampled genome or anchor).
Classes: tm (thermophiles >= 60 C against mesophiles 20-40 C, same phyla) or mm (two disjoint mesophile samples of the
same phyla, the control: mesophile orders alternated between the two samples).
usage: rf2.py fit|sim <alndir> <cogs file> <out.tsv> --exch F81|LG --time RED|CHRONO --classes tm|mm|sf --bank bank.npy
       [--seed s] [--clock sd] [--offbank beta] [--nmax 32] [--nmin 10] [--exclude phylum,phylum] [--tlo 60 --thi 1e9]
       [--ratefile ../rate/cov_rate.tsv --rq 0.25] [--savew] [--orders_per k --genera_per g] [--alpha2]
  --tlo/--thi: growth temperature window of the thermophile class; --classes sf: slow against fast mesophiles (marker
  rate relative to the phylum, lower and upper rq quantiles); --savew: write the class weights and compositions;
  --orders_per/--genera_per: orders per phylum and genera per order drawn; --alpha2: a gamma shape per class.
  sim: fits the family, then simulates on the same trees (rate: mu_t = 0.7 mu_m with the mesophile profiles in both;
       profile: one rate, the profiles fitted to each class; both) and refits. --clock sd multiplies every branch by a
       lognormal factor (sd of log) in the simulation only (relaxed clock); --offbank beta draws each site's true profile
       from Dirichlet(beta P_k) in the simulation only. The realised stationary information of the simulated sites is
       reported (real_D). ASCII only."""
import sys, os, argparse, numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import gammainc, gammaincinv
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
from tree import parse, prune, postorder, children
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}; G = 4
def load_lg(fn):
    order = 'ARNDCQEGHILKMFPSTWYV'; v = [float(x) for x in open(fn).read().split()[:190]]
    S = np.zeros((20, 20)); k = 0
    for i in range(1, 20):
        for j in range(i): S[i, j] = S[j, i] = v[k]; k += 1
    perm = [order.index(a) for a in AA]; return S[np.ix_(perm, perm)]
def gamma_rates(alpha):
    q = gammaincinv(alpha, np.arange(1, G) / G) / alpha; e = np.r_[0, q, np.inf]
    return (gammainc(alpha + 1, e[1:] * alpha) - gammainc(alpha + 1, e[:-1] * alpha)) * G
class Model:
    def __init__(self, P, exch, S=None):
        self.P = P; self.K = len(P); self.exch = exch
        if exch == 'LG':
            bg = P.mean(0); c0 = (bg[:, None] * S * bg[None, :]).sum(); self.S = S / c0
            self.U = np.zeros((self.K, 20, 20)); self.lam = np.zeros((self.K, 20)); self.sp = np.sqrt(P)
            for k in range(self.K):
                Q = self.S * P[k][None, :]; np.fill_diagonal(Q, 0); np.fill_diagonal(Q, -Q.sum(1))
                A = self.sp[k][:, None] * Q / self.sp[k][None, :]; A = (A + A.T) / 2
                self.lam[k], self.U[k] = np.linalg.eigh(A)
    def trans(self, t, mu, rates):
        """P[g, k, a, b] for branch length t"""
        if self.exch == 'F81':
            e = np.exp(-mu * rates * t)[:, None, None, None]
            return e * np.eye(20)[None, None] + (1 - e) * self.P[None, :, None, :]
        E = np.exp(self.lam[None, :, :] * (mu * rates * t)[:, None, None])          # G, K, 20
        M = self.U[None] * E[:, :, None, :]                                          # G, K, 20, 20
        Pt = (M @ np.swapaxes(self.U, -1, -2)[None]) * (self.sp[None, :, None, :] / self.sp[None, :, :, None])
        return np.maximum(Pt, 0.0)
class Tree:
    def __init__(self, P_, B, N):
        self.order, self.ch = postorder(P_); self.B = B; self.N = N
def site_lik(T, X, M, mu, rates):
    """returns l[i, g, k]"""
    L = len(next(iter(X.values()))); part = {}
    for v in T.order:
        if not T.ch[v]: part[v] = None; continue
        acc = None
        for c in T.ch[v]:
            Pt = M.trans(T.B[c], mu, rates)                                          # G, K, 20, 20
            if part[c] is None:                                                      # leaf: gather columns
                x = X[T.N[c]]; ok = x < 20; m = np.ones((G, M.K, L, 20))
                m[:, :, ok, :] = np.swapaxes(Pt[:, :, :, x[ok]], -1, -2)
            else:
                m = part[c] @ np.swapaxes(Pt, -1, -2)
            part.pop(c); acc = m if acc is None else acc * m
        # rescale to avoid underflow (per site, constant across g and k is not allowed, so keep exact)
        part[v] = acc
    root = part[0]
    return np.einsum('gkla,ka->lgk', root, M.P)
def loglik(l, w): return np.log((l.mean(1) * w[None, :]).sum(1) + 1e-300).sum()
def em_w(l, w, it=40):
    lm = l.mean(1)
    for _ in range(it):
        R = lm * w[None, :]; R /= R.sum(1, keepdims=True) + 1e-300; w = (R.sum(0) + 0.01) / (len(R) + 0.01 * len(w))
    return w, R
def fit_family(data, M, shared_mu=False, alpha2=False):
    if alpha2: return fit_family_a2(data, M)
    K = M.K; w = [np.full(K, 1.0 / K), np.full(K, 1.0 / K)]; alpha = 1.0
    # rates are searched over six orders of magnitude around one substitution per mean branch length (tree units differ)
    mb = np.mean([np.mean(T.B[1:]) for T, X in data]); mu = [1.0 / mb, 1.0 / mb]
    lo, hi = np.log(1e-3 / mb), np.log(1e3 / mb)
    def total(mu_, alpha_, w_):
        r = gamma_rates(alpha_); return sum(loglik(site_lik(T, X, M, mu_[c], r), w_[c]) for c, (T, X) in enumerate(data))
    for rnd in range(6):
        r = gamma_rates(alpha)
        for c, (T, X) in enumerate(data): w[c], _ = em_w(site_lik(T, X, M, mu[c], r), w[c])
        if shared_mu:
            f = lambda lm: -total([np.exp(lm)] * 2, alpha, w); m_ = minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-3}).x; mu = [np.exp(m_)] * 2
        else:
            for c, (T, X) in enumerate(data):
                f = lambda lm: -loglik(site_lik(T, X, M, np.exp(lm), r), w[c])
                mu[c] = np.exp(minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-3}).x)
        f = lambda la: -total(mu, np.exp(la), w); alpha = np.exp(minimize_scalar(f, bounds=(np.log(0.05), np.log(20)), method='bounded', options={'xatol': 1e-3}).x)
    r = gamma_rates(alpha); post = []
    for c, (T, X) in enumerate(data): w[c], R = em_w(site_lik(T, X, M, mu[c], r), w[c]); post.append(R)
    return dict(mu=mu, alpha=alpha, w=w, post=post, ll=total(mu, alpha, w))
def fit_family_a2(data, M):
    """as fit_family with a rate per class, but also a gamma shape per class"""
    K = M.K; w = [np.full(K, 1.0 / K), np.full(K, 1.0 / K)]; alpha = [1.0, 1.0]
    mb = np.mean([np.mean(T.B[1:]) for T, X in data]); mu = [1.0 / mb, 1.0 / mb]; lo, hi = np.log(1e-3 / mb), np.log(1e3 / mb)
    for rnd in range(6):
        for c, (T, X) in enumerate(data):
            r = gamma_rates(alpha[c]); w[c], _ = em_w(site_lik(T, X, M, mu[c], r), w[c])
            f = lambda lm: -loglik(site_lik(T, X, M, np.exp(lm), r), w[c])
            mu[c] = np.exp(minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-3}).x)
            f = lambda la: -loglik(site_lik(T, X, M, mu[c], gamma_rates(np.exp(la))), w[c])
            alpha[c] = np.exp(minimize_scalar(f, bounds=(np.log(0.05), np.log(20)), method='bounded', options={'xatol': 1e-3}).x)
    post = []; ll = 0.0
    for c, (T, X) in enumerate(data):
        l = site_lik(T, X, M, mu[c], gamma_rates(alpha[c])); w[c], R = em_w(l, w[c]); post.append(R); ll += loglik(l, w[c])
    return dict(mu=mu, alpha=alpha, w=w, post=post, ll=ll)
def read(fn):
    H, S = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip().split('|')); S.append([])
        else: S[-1].append(l.strip())
    return H, [''.join(s) for s in S]
RATE = {}; SIZE = {}; ALLOW = None
def candidates(H, classes, rng, orders_per=2, genera_per=2, exclude=(), tlo=60.0, thi=1e9, rq=None, rr=None, mlo=20.0, mhi=40.0, balance=False):
    """per phylum shared by thermophiles and mesophiles: up to orders_per orders and genera_per genera per order;
    genomes of the phyla in exclude are left out of both classes. Thermophiles: tlo <= t < thi. classes 'sf': the two
    classes are slow and fast mesophiles (relative marker rate within the phylum at or below the quantile rq, or at or
    above 1 - rq, of all mesophile genomes with a rate; RATE holds the rates and the two cut points). rr = (lo, hi):
    both classes only from genomes with lo <= relative marker rate < hi (rate-matched comparison). mlo, mhi: bounds of
    the mesophile class of classes 'tm' and 'mm' (mlo <= t <= mhi; 20 and 40 unless given). balance (classes 'tm'):
    the two classes get the same number of orders per phylum and the same number of genomes per order (the orders of
    each class in random order, those with at least genera_per genomes first, paired by rank), so that the samples of
    the two classes have the same shape whatever the sizes of the two pools"""
    T_, M_ = {}, {}
    for i, h in enumerate(H):
        if h[3] in exclude: continue
        if ALLOW is not None and h[0] not in ALLOW: continue
        t = float(h[1])
        if classes == 'ls':                     # large against small mesophile genomes (upper/lower quarter of genome size)
            z = SIZE.get(h[0])
            if z is None or not (20 <= t <= 40): continue
            if rr is not None:
                r = RATE.get(h[0])
                if r is None or not (rr[0] <= r < rr[1]): continue
            if z >= SIZE['_hi']: T_.setdefault(h[3], {}).setdefault(h[4], []).append(i)
            elif z <= SIZE['_lo']: M_.setdefault(h[3], {}).setdefault(h[4], []).append(i)
            continue
        if classes == 'sf':
            r = RATE.get(h[0])
            if r is None or not (20 <= t <= 40): continue
            if r <= RATE['_lo']: T_.setdefault(h[3], {}).setdefault(h[4], []).append(i)
            elif r >= RATE['_hi']: M_.setdefault(h[3], {}).setdefault(h[4], []).append(i)
            continue
        if rr is not None:
            r = RATE.get(h[0])
            if r is None or not (rr[0] <= r < rr[1]): continue
        if tlo <= t < thi: T_.setdefault(h[3], {}).setdefault(h[4], []).append(i)
        elif mlo <= t <= mhi: M_.setdefault(h[3], {}).setdefault(h[4], []).append(i)
    ph = sorted(set(T_) & set(M_)); pick = [[], []]
    for p in ph:
        if balance and classes == 'tm':
            od = []
            for D in (T_, M_):
                o = list(D[p]); rng.shuffle(o); o.sort(key=lambda x: -min(len(D[p][x]), genera_per)); od.append(o)
            for oa, ob in zip(od[0][:orders_per], od[1][:orders_per]):
                ga = list(T_[p][oa]); rng.shuffle(ga); gb = list(M_[p][ob]); rng.shuffle(gb); k = min(len(ga), len(gb), genera_per)
                pick[0] += ga[:k]; pick[1] += gb[:k]
            continue
        if classes in ('tm', 'sf', 'ls'):
            for c, D in enumerate((T_, M_)):
                orders = list(D[p]); rng.shuffle(orders)
                for o in orders[:orders_per]:
                    g = list(D[p][o]); rng.shuffle(g); pick[c] += g[:genera_per]
        else:
            # control: orders dealt alternately to the two samples, starting with a random one in each phylum so that
            # neither sample gets the extra order of phyla with an odd number of orders more often
            orders = list(M_[p]); rng.shuffle(orders); off = int(rng.integers(2))
            for j, o in enumerate(orders[:2 * orders_per]):
                g = list(M_[p][o]); rng.shuffle(g); pick[(j + off) % 2] += g[:genera_per]
    return pick, len(ph)
class Chrono:
    def __init__(self, tz, chrono_nwk, tips_tsv):
        P_, B, N = tz['parent'], tz['blen'], tz['names']; self.N = N; n = len(P_)
        order, ch = postorder(P_); self.P_ = P_
        tin = np.zeros(n, int); tout = np.zeros(n, int); clock = 0; st = [(0, False)]
        while st:
            v, done = st.pop()
            if done: tout[v] = clock; continue
            tin[v] = clock; clock += 1; st.append((v, True))
            for c in ch[v]: st.append((c, False))
        self.tin, self.tout = tin, tout
        code = {}; 
        for l in open(tips_tsv).read().splitlines()[1:]:
            f = l.split('\t'); code[f[1]] = f[0]
        self.code = code; idx = {a: i for i, a in enumerate(N)}
        self.anchor_nodes = np.array([idx[a] for a in code if a in idx])
        cnt = np.zeros(n, int); isA = np.zeros(n, bool); isA[self.anchor_nodes] = True
        for v in order: cnt[v] = isA[v] + sum(cnt[c] for c in ch[v])
        self.cnt = cnt; self.idx = idx; self.ch = ch
        cp, cb, cn = parse(open(chrono_nwk).read()); self.cp, self.cb, self.cn = cp, cb, cn
    def under(self, x, c): return self.tin[c] <= self.tin[x] and self.tout[x] <= self.tout[c]
    def anchor(self, acc, rng):
        v = self.idx.get(acc)
        if v is None: return None
        u = v
        while u >= 0 and self.cnt[u] == 0: u = self.P_[u]
        if u < 0: return None
        # anchors under u
        As = [a for a in self.anchor_nodes if self.under(a, u)]
        return u, int(rng.choice(As))
    def accept(self, accs, rng):
        out = []
        for a in accs:
            r = self.anchor(a, rng)
            if r is None: continue
            u, an = r; g = self.idx[a]; ok = True
            for (g2, u2, an2, _) in out:
                if self.under(g2, u) or self.under(an2, u) or self.under(g, u2) or self.under(an, u2) or an == an2: ok = False; break
            if ok: out.append((g, u, an, a))
        return out
    def tree(self, acc_anchor):
        """chronogram pruned to the anchors, tips renamed to the genomes they stand for"""
        keep = {self.code[self.N[an]]: a for (g, u, an, a) in acc_anchor}
        p, b, nm = prune(self.cp, self.cb, self.cn, set(keep))
        nm = np.array([keep.get(x, x) for x in nm], dtype=object); return p, b, nm
_RS = {}
def red_span(tz, names):
    """total RED branch length of the subtree of the GTDB tree on the tips in names, as prune(...)[1].sum() on blen_red"""
    if 'P' not in _RS: _RS['P'] = tz['parent'].tolist(); _RS['B'] = tz['blen_red'].tolist(); _RS['I'] = {a: i for i, a in enumerate(tz['names'])}
    P, B, I = _RS['P'], _RS['B'], _RS['I']; cnt = {}
    for a in names:
        v = I[a]
        while v >= 0: cnt[v] = cnt.get(v, 0) + 1; v = P[v]
    n = len(names); return sum(B[v] for v, c in cnt.items() if c < n)
def prepare(alnfile, tz, rng, args, chrono=None):
    op = getattr(args, 'orders_per', None) or (4 if args.time == 'CHRONO' else 2)
    H, S = read(alnfile); draw = lambda: candidates(H, args.classes, rng, orders_per=op, genera_per=getattr(args, 'genera_per', None) or 2,
                                                exclude=set(filter(None, getattr(args, 'exclude', '').split(','))),
                                                tlo=getattr(args, 'tlo', 60.0), thi=getattr(args, 'thi', 1e9), rr=getattr(args, 'rr', None),
                                                mlo=getattr(args, 'mlo', 20.0), mhi=getattr(args, 'mhi', 40.0), balance=getattr(args, 'balance', False))
    pick, nph = draw()
    if args.time == 'CHRONO':
        acc = []
        for c in range(2):
            ids = list(pick[c]); rng.shuffle(ids); ok = chrono.accept([H[i][0] for i in ids], rng)
            keep = {a for (_, _, _, a) in ok}; acc.append(([i for i in ids if H[i][0] in keep], ok))
        n = min(len(acc[0][0]), len(acc[1][0]), args.nmax)
        if n < args.nmin: return None
        idx = [acc[c][0][:n] for c in range(2)]
    else:
        K = int(getattr(args, 'match', 0) or 0); best = None
        for j in range(max(K, 1)):      # --match K: of K draws keep the one in which the two classes span the most similar RED
            if j: pick, nph = draw()
            n = min(len(pick[0]), len(pick[1]), args.nmax)
            if n < args.nmin:
                if K > 1: continue
                return None
            idx = [list(rng.choice(pick[c], n, replace=False)) for c in range(2)]
            if K <= 1: break
            d = abs(np.log(red_span(tz, [H[i][0] for i in idx[0]]) / red_span(tz, [H[i][0] for i in idx[1]])))
            if best is None or d < best[0]: best = (d, idx, n)
        if K > 1:
            if best is None: return None
            _, idx, n = best
    A = np.array([[IDX.get(ch, 20) for ch in S[i].upper()] for i in idx[0] + idx[1]], dtype=np.int16)
    keep = (A == 20).mean(0) < 0.2; A = A[:, keep]; args._keptcols = np.flatnonzero(keep)
    out = []
    for c in range(2):
        rows = idx[c]; names = {H[i][0] for i in rows}
        if args.time == 'CHRONO':
            ok = {a: x for x in acc[c][1] for a in [x[3]] if a in names}; p, b, nm = chrono.tree(list(ok.values()))
        else:
            p, b, nm = prune(tz['parent'], tz['blen_red'], tz['names'], names)
        T = Tree(p, b, nm); X = {H[i][0]: A[c * n + j] for j, i in enumerate(rows)}
        tips = {nm[v] for v in range(len(p)) if not T.ch[v]}
        assert tips == names, 'tree tips and sample differ: %s' % sorted(names ^ tips)[:5]
        pb, bb, _ = prune(tz['parent'], tz['blen'], tz['names'], names)
        out.append((T, X, b.sum(), bb.sum()))
    return out, A, n, nph
def simulate(T, M, w, mu, alpha, L, rng, clock=0.0, offbank=0.0):
    r = gamma_rates(alpha); k = rng.choice(M.K, L, p=w); g = rng.integers(0, G, L)
    if offbank > 0:
        prof = np.array([rng.dirichlet(offbank * M.P[kk]) for kk in k]); prof = np.maximum(prof, 1e-6); prof /= prof.sum(1, keepdims=True)
    else: prof = M.P[k]
    def draw(p): u = rng.random(len(p))[:, None]; return np.minimum((np.cumsum(p, 1) < u).sum(1), 19)
    state = {0: draw(prof)}; X = {}
    for v in T.order[::-1]:
        for c in T.ch[v]:
            t = T.B[c] * (np.exp(rng.normal(0, clock)) if clock > 0 else 1.0)
            if M.exch == 'F81' or offbank > 0:
                if M.exch == 'F81':
                    e = np.exp(-mu * r[g] * t); keep = rng.random(L) < e; state[c] = np.where(keep, state[v], draw(prof))
                else:   # LG with off-bank site profiles: per site matrices
                    new = np.empty(L, int)
                    for i in range(L):
                        Q = M.S * prof[i][None, :]; np.fill_diagonal(Q, 0); np.fill_diagonal(Q, -Q.sum(1))
                        sp = np.sqrt(prof[i]); Asym = sp[:, None] * Q / sp[None, :]; Asym = (Asym + Asym.T) / 2
                        lam, U = np.linalg.eigh(Asym); Pt = (U * np.exp(lam * mu * r[g[i]] * t)) @ U.T * (sp[None, :] / sp[:, None])
                        p_ = np.maximum(Pt[state[v][i]], 0); new[i] = rng.choice(20, p=p_ / p_.sum())
                    state[c] = new
            else:
                Pt = M.trans(t, mu, r)                                               # G, K, 20, 20
                rows = Pt[g, k, state[v]]; state[c] = draw(rows / rows.sum(1, keepdims=True))
        if not T.ch[v]: X[T.N[v]] = state[v]
    return X, prof
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('mode'); ap.add_argument('alndir'); ap.add_argument('cogs'); ap.add_argument('out')
    ap.add_argument('--exch', default='LG'); ap.add_argument('--time', default='RED'); ap.add_argument('--classes', default='tm')
    ap.add_argument('--bank', default=os.path.join(DATA, 'bank64.npy')); ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--clock', type=float, default=0.0); ap.add_argument('--offbank', type=float, default=0.0)
    ap.add_argument('--nmax', type=int, default=32); ap.add_argument('--nmin', type=int, default=10)
    ap.add_argument('--exclude', default='', help='comma separated phyla left out of both classes')
    ap.add_argument('--tlo', type=float, default=60.0); ap.add_argument('--thi', type=float, default=1e9)
    ap.add_argument('--ratefile', default=os.path.join(DATA, 'rate_cov.tsv')); ap.add_argument('--rq', type=float, default=0.25)
    ap.add_argument('--savew', action='store_true', help='also write the class weights and compositions')
    ap.add_argument('--orders_per', type=int, default=None); ap.add_argument('--genera_per', type=int, default=None)
    ap.add_argument('--alpha2', action='store_true', help='a gamma shape per class (alpha column: thermophiles,mesophiles)')
    ap.add_argument('--savecols', action='store_true', help='also write per-column posterior stationary information (out + .cols.tsv)')
    args = ap.parse_args(); rng = np.random.default_rng(args.seed)
    if args.classes == 'sf':
        L_ = open(args.ratefile).read().splitlines(); hd = L_[0].split('\t'); ia, ir = hd.index('acc'), hd.index('rate_phy')
        for l in L_[1:]:
            x = l.split('\t')
            if x[ir] not in ('', 'NA', 'nan'): RATE[x[ia]] = float(x[ir])
        v = np.array(list(RATE.values())); RATE['_lo'], RATE['_hi'] = np.quantile(v, args.rq), np.quantile(v, 1 - args.rq)
    tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
    chrono = Chrono(tz, os.path.join(DATA, 'Figure3_timetree.nwk'), os.path.join(DATA, 'chrono_tips.tsv')) if args.time == 'CHRONO' else None
    P = np.load(args.bank); M = Model(P, args.exch, load_lg(os.path.join(DATA, 'lg.dat')) if args.exch == 'LG' else None)
    cogs = open(args.cogs).read().split(); done = set()
    if os.path.exists(args.out): done = {l.split('\t')[0] for l in open(args.out)}
    f = open(args.out, 'a')
    cols = ['cog', 'mode', 'exch', 'time', 'classes', 'n', 'nphyla', 'L', 'tree_t', 'tree_m', 'treeSub_t', 'treeSub_m', 'mu_t', 'mu_m', 'alpha', 'll1',
            'D_t', 'D_m', 'Dpost_t', 'Dpost_m', 'll0', 'mu0', 'D0_t', 'D0_m', 'counts_t', 'counts_m', 'true_mu_t', 'true_mu_m', 'true_D_t', 'true_D_m', 'real_D_t', 'real_D_m']
    if args.savew: cols += ['w_t', 'w_m', 'phi_t', 'phi_m']
    if not done: f.write('\t'.join(cols) + '\n'); f.flush()
    for cog in cogs:
        if cog in done: continue
        r = prepare(os.path.join(args.alndir, cog + '.aln'), tz, rng, args, chrono)
        if r is None: continue
        cls, A, n, nph = r; L = A.shape[1]
        phi = [np.bincount(A[c * n:(c + 1) * n][A[c * n:(c + 1) * n] < 20], minlength=20) + 1.0 for c in range(2)]; phi = [x / x.sum() for x in phi]
        kl = [(P * np.log2(P / phi[c][None, :])).sum(1) for c in range(2)]
        def counts_D(B, ph):
            s = 0.0
            for j in range(B.shape[1]):
                x = B[:, j][B[:, j] < 20]; q = np.bincount(x, minlength=20) / max(len(x), 1); nz = q > 0; s += (q[nz] * np.log2(q[nz] / ph[nz])).sum()
            return s
        data = [(T, X) for T, X, _, _ in cls]
        def row(mode_, m1, m0, cnt, truth):
            d1 = [(L * (m1['w'][c] * kl[c]).sum(), (m1['post'][c] * kl[c][None, :]).sum()) for c in range(2)]
            d0 = [L * (m0['w'][c] * kl[c]).sum() for c in range(2)]
            v = [cog, mode_, args.exch, args.time, args.classes, n, nph, L, '%.4f' % cls[0][2], '%.4f' % cls[1][2], '%.4f' % cls[0][3], '%.4f' % cls[1][3],
                 '%.5g' % m1['mu'][0], '%.5g' % m1['mu'][1], ('%.3f,%.3f' % tuple(m1['alpha'])) if isinstance(m1['alpha'], list) else '%.3f' % m1['alpha'], '%.3f' % m1['ll'], '%.3f' % d1[0][0], '%.3f' % d1[1][0], '%.3f' % d1[0][1], '%.3f' % d1[1][1],
                 '%.3f' % m0['ll'], '%.5g' % m0['mu'][0], '%.3f' % d0[0], '%.3f' % d0[1], '%.3f' % cnt[0], '%.3f' % cnt[1]] + truth
            if args.savew: v += [','.join('%.5g' % x for x in m1['w'][c]) for c in range(2)] + [','.join('%.5g' % x for x in phi[c]) for c in range(2)]
            f.write('\t'.join(map(str, v)) + '\n'); f.flush()
        if args.mode == 'fit':
            m1 = fit_family(data, M, alpha2=args.alpha2); m0 = fit_family(data, M, shared_mu=True)
            if args.savecols:
                fc = open(args.out + '.cols.tsv', 'a')
                if fc.tell() == 0: fc.write('cog\tcol\tDpost_t\tDpost_m\tH_t\tH_m\tVpost_t\tVpost_m\n')
                # Vpost_c: posterior mean over the bank of Var_P[ln(P/phi_c)] (nats^2), the per-column factor of Eq. 5
                var = []
                for c in range(2):
                    lr = np.log(P / phi[c][None, :]); var.append((P * lr ** 2).sum(1) - (P * lr).sum(1) ** 2)
                for j, col in enumerate(args._keptcols):
                    hh = []
                    for c in range(2):
                        x = A[c * n:(c + 1) * n, j]; x = x[x < 20]; q = np.bincount(x, minlength=20) / max(len(x), 1); nz = q > 0; hh.append(-(q[nz] * np.log2(q[nz])).sum())
                    fc.write('%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n' % (cog, col, (m1['post'][0][j] * kl[0]).sum(), (m1['post'][1][j] * kl[1]).sum(), hh[0], hh[1],
                                                                       (m1['post'][0][j] * var[0]).sum(), (m1['post'][1][j] * var[1]).sum()))
                fc.close()
            row('fit', m1, m0, [counts_D(A[c * n:(c + 1) * n], phi[c]) for c in range(2)], [''] * 6); continue
        base = fit_family(data, M)
        for scen in ('rate', 'profile', 'both'):
            mus = [0.7 * base['mu'][1] if scen != 'profile' else base['mu'][1], base['mu'][1]]
            ws = [base['w'][1], base['w'][1]] if scen == 'rate' else [base['w'][0], base['w'][1]]
            sims = [simulate(T, M, ws[c], mus[c], base['alpha'], L, rng, args.clock, args.offbank) for c, (T, X) in enumerate(data)]
            sd = [(T, sims[c][0]) for c, (T, X) in enumerate(data)]
            real = [(sims[c][1] * np.log2(sims[c][1] / phi[c][None, :])).sum() for c in range(2)]
            m1 = fit_family(sd, M); m0 = fit_family(sd, M, shared_mu=True)
            cnt = [counts_D(np.array(list(sd[c][1].values())), phi[c]) for c in range(2)]
            tD = [L * (ws[c] * kl[c]).sum() for c in range(2)]
            row('sim_' + scen, m1, m0, cnt, ['%.5g' % mus[0], '%.5g' % mus[1], '%.3f' % tD[0], '%.3f' % tD[1], '%.3f' % real[0], '%.3f' % real[1]])
if __name__ == '__main__': main()

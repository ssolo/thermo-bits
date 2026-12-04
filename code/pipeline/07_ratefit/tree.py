"""Minimal tree tools for ratefit: iterative Newick parser (quoted labels allowed), relative evolutionary divergence
(RED, Parks et al. 2018: RED(child) = RED(parent) + a/(a+b) (1 - RED(parent)), a the branch length to the parent, b the
mean distance from the child to its leaves; leaves 1, root 0), pruning to a set of tips with unary nodes merged.
Trees are arrays: parent[i], blen[i], name[i]; node 0 is the root. ASCII only."""
import numpy as np
def parse(s):
    s = s.strip().rstrip(';'); parent = [-1]; blen = [0.0]; name = ['']; stack = [0]; cur = 0; i = 0; n = len(s)
    while i < n:
        c = s[i]
        if c == '(':
            parent.append(cur); blen.append(0.0); name.append(''); cur = len(parent) - 1; stack.append(cur); i += 1
        elif c == ',':
            stack.pop(); p = stack[-1]; parent.append(p); blen.append(0.0); name.append(''); cur = len(parent) - 1; stack.append(cur); i += 1
        elif c == ')':
            stack.pop(); cur = stack[-1]; i += 1
        elif c == ':':
            j = i + 1
            while j < n and s[j] not in ',();': j += 1
            blen[cur] = float(s[i + 1:j]); i = j
        elif c == "'":
            j = s.index("'", i + 1); name[cur] = s[i + 1:j]; i = j + 1
        else:
            j = i
            while j < n and s[j] not in ':,();': j += 1
            if j == i: raise ValueError('unexpected character %r at position %d of the Newick string' % (s[i], i))
            name[cur] = s[i:j].strip(); i = j
    # node 0 is the root: '(' opens the child list of the current node, so the outermost '(' opens that of node 0
    P = np.array(parent); B = np.array(blen); N = np.array(name, dtype=object)
    assert (P < 0).sum() == 1, 'more than one root'
    return P, B, N
def children(P):
    ch = [[] for _ in range(len(P))]
    for i, p in enumerate(P):
        if p >= 0: ch[p].append(i)
    return ch
def postorder(P):
    ch = children(P); out = []; st = [(0, False)]
    while st:
        v, done = st.pop()
        if done: out.append(v); continue
        st.append((v, True))
        for c in ch[v]: st.append((c, False))
    return out, ch
def red(P, B):
    order, ch = postorder(P); n = len(P); sumd = np.zeros(n); nl = np.zeros(n)
    for v in order:
        if not ch[v]: nl[v] = 1; continue
        for c in ch[v]: nl[v] += nl[c]; sumd[v] += sumd[c] + B[c] * nl[c]
    mean = sumd / np.maximum(nl, 1); R = np.zeros(n)
    for v in order[::-1]:
        if P[v] < 0: continue
        p = P[v]
        if not ch[v]: R[v] = 1.0; continue
        a, b = B[v], mean[v]; R[v] = R[p] + (a / (a + b) if a + b > 0 else 0) * (1 - R[p])
    return R
def prune(P, B, N, keep):
    """returns (parent, blen, names) of the subtree on the tips in keep, unary nodes merged, re-rooted at the MRCA"""
    order, ch = postorder(P); n = len(P); has = np.zeros(n, bool)
    for v in order:
        if not ch[v]: has[v] = N[v] in keep
        else: has[v] = any(has[c] for c in ch[v])
    # descend from root to MRCA
    r = 0
    while True:
        k = [c for c in ch[r] if has[c]]
        if len(k) == 1: r = k[0]
        else: break
    newP, newB, newN = [-1], [0.0], [N[r]]; st = [(r, 0)]
    while st:
        v, nv = st.pop()
        for c in ch[v]:
            if not has[c]: continue
            L = B[c]; u = c
            while True:
                k = [x for x in ch[u] if has[x]]
                if len(k) == 1: u = k[0]; L += B[u]
                else: break
            newP.append(nv); newB.append(L); newN.append(N[u]); st.append((u, len(newP) - 1))
    return np.array(newP), np.array(newB), np.array(newN, dtype=object)
def newick(P, B, N):
    ch = children(P)
    def rec(v):
        s = '(' + ','.join(rec(c) for c in ch[v]) + ')' if ch[v] else str(N[v])
        return s + ':%.6f' % B[v]
    return rec(0) + ';'

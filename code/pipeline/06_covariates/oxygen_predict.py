"""Aerobe probability per genome from COG presence, with the training set of the oxygen predictor of Davin et al. 2025
(binarised COG profiles, gradient boosted trees). usage: oxygen_predict.py train.npz genome_cog.tsv out.tsv"""
import sys, numpy as np
from xgboost import XGBClassifier
from sklearn.model_selection import StratifiedKFold
tr, cogf, out = sys.argv[1:4]
d = np.load(tr, allow_pickle=True); X, y, feat = d['X'], d['y'], [str(f) for f in d['feat']]
fi = {f: i for i, f in enumerate(feat)}
def model(): return XGBClassifier(n_estimators=300, max_depth=4, learning_rate=0.1, subsample=0.8, colsample_bytree=0.5, n_jobs=16)
acc = []
for a, b in StratifiedKFold(5, shuffle=True, random_state=1).split(X, y):
    m = model().fit(X[a], y[a]); acc.append(((m.predict_proba(X[b])[:, 1] > 0.5) == y[b]).mean())
print('5-fold accuracy on the training set', np.round(acc, 3), flush=True)
gi = {}; rows = []
for l in open(cogf):
    g, c = l.split('\t')[:2]
    if c in fi: rows.append((gi.setdefault(g, len(gi)), fi[c]))
G = np.zeros((len(gi), len(feat)), dtype=np.uint8); r = np.array(rows); G[r[:, 0], r[:, 1]] = 1
print('genomes', len(gi), 'mean features present', G.sum(1).mean(), 'training', X.sum(1).mean(), flush=True)
p = model().fit(X, y).predict_proba(G)[:, 1]
with open(out, 'w') as f:
    f.write('acc\tp_aerobe\tn_feat\n')
    for g, i in gi.items(): f.write('%s\t%.4f\t%d\n' % (g, p[i], G[i].sum()))

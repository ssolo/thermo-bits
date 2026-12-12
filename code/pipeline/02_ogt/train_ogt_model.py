#!/usr/bin/env python3
"""Refit one per-split noise-robust OGT MoE (3-tuple clf/reg_lo/reg_hi).
Run under `module load python/3.11.4` (xgboost 3.1.1). One split per array task.
Resume-safe: skips if the output pkl already exists.

  python3 train_ogt_model.py <split>

Reads ogt_cog.csv COUNTS + train accessions from $OGT_TRAINING_DIR.
Recipe = Anzhelika's augment_data_with_noise (x100 Poisson, mean_fp=0.1 mean_fn=1.0,
exp rates) + balanced gating (split 45 C) + low/high squared-error regressors.
"""
import os
import sys

import numpy as np
import pandas as pd

TRAIN_DIR = os.environ["OGT_TRAINING_DIR"]   # ogt_cog.csv and input_data/COGs/phylum/train_annot_* of Koldaeva et al.
OUT = os.environ["OGT_MODEL_DIR"]        # one refit_split_<s>.pkl per split is written here
OGT_BOUNDARY = 45.0
XGB = dict(n_estimators=500, learning_rate=0.05, max_depth=5, subsample=0.7,
           colsample_bytree=0.7, reg_alpha=1.0, reg_lambda=2.0, min_child_weight=5,
           tree_method="hist", n_jobs=-1)


def augment_counts(X, n_clones, mean_fp, mean_fn, rng):
    N, F = X.shape
    blocks = [X.astype(np.float32)]
    for _ in range(n_clones):
        fp = rng.exponential(mean_fp, N).astype(np.float32)
        fn = rng.exponential(mean_fn, N).astype(np.float32)
        losses = rng.poisson(X * fn[:, None]).astype(np.float32)
        g = np.clip(X - losses, 0, None)
        g = g + rng.poisson(np.broadcast_to(fp[:, None], (N, F))).astype(np.float32)
        blocks.append(g.astype(np.float32))
    return np.vstack(blocks)


def train_robust(Xtr, ytr, seed, n_clones=100):
    """7-tuple MoE (clf, rlo, rhi, rlo10, rlo90, rhi10, rhi90): point estimate from
    clf/rlo/rhi (indices 0-2, == the old 3-tuple) plus q10/q90 quantile regressors per
    expert (indices 3-6) so predict can emit combined_var (law of total variance) for
    the OGT calibration-error panel. Verbatim recipe of reproduce_ogt_ancestral.train_moe."""
    from xgboost import XGBClassifier, XGBRegressor
    from sklearn.utils.class_weight import compute_class_weight
    rng = np.random.default_rng(seed)
    Xa = augment_counts(Xtr.astype(np.float32), n_clones, 0.1, 1.0, rng)
    ya = np.tile(ytr.astype(np.float32), n_clones + 1)
    rid = (ya >= OGT_BOUNDARY).astype(int)
    w = compute_class_weight("balanced", classes=np.unique(rid), y=rid)
    sw = np.array([dict(zip(np.unique(rid), w))[c] for c in rid], dtype=np.float32)
    clf = XGBClassifier(**XGB).fit(Xa, rid, sample_weight=sw)
    lo, hi = ya < OGT_BOUNDARY, ya >= OGT_BOUNDARY

    def reg(alpha=None):
        if alpha is None:
            return XGBRegressor(objective="reg:squarederror", eval_metric="rmse", **XGB)
        return XGBRegressor(objective="reg:quantileerror", quantile_alpha=alpha, **XGB)

    rlo = reg().fit(Xa[lo], ya[lo]); rhi = reg().fit(Xa[hi], ya[hi])
    rlo10 = reg(0.1).fit(Xa[lo], ya[lo]); rlo90 = reg(0.9).fit(Xa[lo], ya[lo])
    rhi10 = reg(0.1).fit(Xa[hi], ya[hi]); rhi90 = reg(0.9).fit(Xa[hi], ya[hi])
    print(f"   augmented {Xa.shape[0]}x{Xa.shape[1]} (lo={lo.sum()} hi={hi.sum()})", flush=True)
    return (clf, rlo, rhi, rlo10, rlo90, rhi10, rhi90)


def main():
    s = int(sys.argv[1])
    out = f"{OUT}/refit_split_{s}.pkl"
    if os.path.exists(out):
        print(f"exists {out}; skip", flush=True)
        return
    df = pd.read_csv(f"{TRAIN_DIR}/ogt_cog.csv")
    cog = [c for c in df.columns if c.startswith("COG")]
    M = df[cog].to_numpy().astype(np.float32)
    acc2i = {a: i for i, a in enumerate(df["accession"])}
    tr = pd.read_csv(f"{TRAIN_DIR}/input_data/COGs/phylum/train_annot_phylum_tax_level_split_{s}", sep="\t")
    ycol = [c for c in tr.columns if c != "accession"][0]
    keep = [i for i, a in enumerate(tr["accession"]) if a in acc2i]
    rows = [acc2i[tr["accession"].iloc[i]] for i in keep]
    y = pd.to_numeric(tr[ycol]).to_numpy()[keep]
    Xtr = M[rows]
    print(f"split {s}: train={len(rows)} thermo={(y >= 45).sum()}", flush=True)
    m = train_robust(Xtr, y, seed=42 + s)
    import joblib
    os.makedirs(OUT, exist_ok=True)
    joblib.dump(m, out)
    print(f"saved {out}", flush=True)


if __name__ == "__main__":
    main()

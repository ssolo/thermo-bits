#!/usr/bin/env python3
"""GTDB bac120 tree with branch lengths in RED units (difference of RED between child and parent), tips named by
accession. usage: make_red.py bac120.tree.gz out_red.npz   (stores parent, blen_subst, blen_red, names)"""
import sys, gzip, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from tree import parse, red
P, B, N = parse(gzip.open(sys.argv[1], 'rt').read())
R = red(P, B); BR = np.where(P >= 0, R - R[np.maximum(P, 0)], 0.0)
tips = np.array([i for i in range(len(P))])
print('nodes', len(P), 'tips', sum(1 for i in range(len(P)) if not any(True for _ in [])) , 'RED range', R.min(), R.max(), 'negative red branches', (BR < -1e-9).sum())
np.savez_compressed(sys.argv[2], parent=P, blen=B, blen_red=BR, names=N.astype(str))

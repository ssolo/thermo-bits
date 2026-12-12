#!/usr/bin/env python3
"""Source of the windows of growth temperature for analysis/windows.py, windows_all.py and genome_counts.py.
draws8 (default): eight draws (71001 to 78001) of every window, all fitted with IQ-TREE 3.0.1:
  ratefit/out3/cat/w32_s<draw>_t<window>.tsv for the four cooler windows (set w32, launched 4 Dec 2026) and
  ratefit/out3/cat/hot_o4_v3_s<draw>.tsv for 70 C or above (set hot, launched 3 Dec 2026); the genomes of every draw are
  in ratefit/out3/draws (replay4.py, no fit): win_s<draw>_t<window>.tsv and hot_o4_s<draw>.tsv.
draws2: the two draws (71001, 72001) of a second, independent run of the same fits (ratefit/out2_runB), which win4.py
  compares with the first; the lists of genomes of this run are not part of the repository.
Select with the environment variable WINDOWS_SRC; WIN4_CAT overrides the directory of the collected files.
Reads only. ASCII only."""
import os, sys, glob, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
SRC = os.environ.get('WINDOWS_SRC', 'draws8'); assert SRC in ('draws8', 'draws2'), SRC
CAT = os.environ.get('WIN4_CAT', paths.OUT3_CAT)
SEEDS = (71001, 72001) if SRC == 'draws2' else tuple(range(71001, 78002, 1000))
def _cat(name):
    d = pd.read_csv(os.path.join(CAT, name + '.tsv'), sep='\t', dtype=str, keep_default_na=False); d = d[(d.cog != 'cog') & (d.cog != '')]
    for c in d.columns:
        if c != 'cog': d[c] = pd.to_numeric(d[c], errors='coerce')
    return d
def raw(w):
    """every family-draw of window w (columns of axis.py), one row per family and draw"""
    if SRC == 'draws2':
        fs = [f for f in glob.glob(paths.OUT2_RUNB + '/axisR_s7[12]001_o4_t%s/part_*.tsv' % w) if os.path.getsize(f) > 0]
        d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); return d[d.cog.notna()]
    d = pd.concat([_cat(('hot_o4_v3_s%d' % s) if w == '70_200' else ('w32_s%d_t%s' % (s, w))) for s in SEEDS], ignore_index=True)
    d['seed'] = d.seed.astype(int); assert set(d.seed) == set(SEEDS), (w, sorted(set(d.seed)))
    return d.drop_duplicates(['cog', 'seed'], keep='last').reset_index(drop=True)
def draws(w):
    """genomes drawn: cog, cls (t or m), acc, seed"""
    rows = []
    for s in SEEDS:
        if SRC == 'draws2': f = paths.OUT2_RUNB_DRAWS + '/w_%d_%s.tsv' % (s, w)
        else: f = paths.OUT3_DRAWS + '/' + (('hot_o4_s%d.tsv' % s) if w == '70_200' else ('win_s%d_t%s.tsv' % (s, w)))
        x = pd.read_csv(f, sep='\t', header=None, names=['cog', 'cls', 'acc']); x['seed'] = s; rows.append(x)
    return pd.concat(rows, ignore_index=True)

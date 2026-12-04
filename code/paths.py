"""Locations of every file that the locally-run code reads or writes.
ROOT is the repository root (the parent of this directory); the environment variable THERMO_BITS_ROOT overrides it.
Every script in code/analysis and code/figures takes its paths from here. ASCII only."""
import os
ROOT = os.path.abspath(os.environ.get('THERMO_BITS_ROOT') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
CODE = os.path.join(ROOT, 'code')
DATA = os.path.join(ROOT, 'data')                      # small redistributable inputs
RESULTS = os.path.join(ROOT, 'results')                # cluster outputs and the products of code/analysis
FIGURES = os.path.join(ROOT, 'figures')                # written by code/figures
TABLES = os.path.join(ROOT, 'tables')                  # LaTeX tables written by code/analysis
# data/
FIGDATA = os.path.join(DATA, 'figdata')
STRUCTURE = os.path.join(DATA, 'structure')
GENOMES = os.path.join(DATA, 'streamlined', 'genomes.tsv')
RATE_COV = os.path.join(DATA, 'rate_cov.tsv')
BANK = os.path.join(DATA, 'bank64.npy')
BANK_W = os.path.join(DATA, 'bank64_w.npy')
LG = os.path.join(DATA, 'lg.dat')
TESTALN = os.path.join(DATA, 'testaln')                # one alignment of the predicted-temperature set (header check of meso_pools.py)
# results/
ANALYSIS = os.path.join(RESULTS, 'analysis')           # JSON / NPZ / txt products of code/analysis
RATEFIT = os.path.join(RESULTS, 'ratefit')
OUT2_DEIGO = os.path.join(RATEFIT, 'out2_deigo')       # pooled designs and controls (IQ-TREE 2.3.6, Deigo)
OUT2_MAC = os.path.join(RATEFIT, 'out2_mac')           # two draws of the windows fitted on a Mac (IQ-TREE 3.0.1)
OUT2_MAC_DRAWS = os.path.join(OUT2_MAC, 'draws')       # genomes of those two draws: NOT shipped (only WINDOWS_SRC=mac2 reads it; see docs/PORT_REPORT.md)
OUT2_SIMS_FITS = os.path.join(RATEFIT, 'out2_sims_fits')   # rf2.py fits and simulations
OUT3_CAT = os.path.join(RATEFIT, 'out3', 'cat')        # collected fits of the windows and checks (collect3.sh)
OUT3_DRAWS = os.path.join(RATEFIT, 'out3', 'draws')    # genomes of every draw (replay4.py)
COUNTS = os.path.join(RESULTS, 'counts')
PLM = os.path.join(RESULTS, 'plm')
DNDS = os.path.join(RESULTS, 'dnds')
# code/
PIPELINE_RATEFIT = os.path.join(CODE, 'pipeline', '07_ratefit')   # rf2.py (amino-acid order read by tilt_calib.py)

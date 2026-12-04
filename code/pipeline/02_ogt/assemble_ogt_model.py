#!/usr/bin/env python3
"""Collect the ten per-split models (refit_split_<s>.pkl, train_ogt_model.py) in one file,
ogt_robust_refit10.pkl: a dict split -> (clf, reg_lo, reg_hi, reg_lo_q10, reg_lo_q90, reg_hi_q10, reg_hi_q90).
predict_ogt.py uses the first three of every split.  usage: assemble_ogt_model.py MODEL_DIR"""
import glob, sys, joblib
d = {int(f.split('_')[-1].split('.')[0]): joblib.load(f) for f in glob.glob(sys.argv[1] + '/refit_split_*.pkl')}
joblib.dump(d, sys.argv[1] + '/ogt_robust_refit10.pkl'); print('assembled', sorted(d))

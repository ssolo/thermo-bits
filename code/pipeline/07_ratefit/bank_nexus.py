#!/usr/bin/env python3
"""Write the profile bank as an IQ-TREE models file: one frequency vector per profile (IQ-TREE amino acid order
ARNDCQEGHILKMFPSTWYV) and the frequency mixture BANK of all of them. usage: bank_nexus.py bank.npy out.nex"""
import sys, numpy as np
AA = 'ACDEFGHIKLMNPQRSTVWY'; IQ = 'ARNDCQEGHILKMFPSTWYV'; perm = [AA.index(a) for a in IQ]
P = np.load(sys.argv[1]); K = len(P)
with open(sys.argv[2], 'w') as f:
    f.write('#nexus\nbegin models;\n')
    for k in range(K):
        f.write('frequency B%03d = %s;\n' % (k, ' '.join('%.8f' % x for x in P[k][perm] / P[k].sum())))
    f.write('frequency BANK = FMIX{%s};\n' % ','.join('B%03d' % k for k in range(K)))
    f.write('end;\n')

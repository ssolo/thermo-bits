#!/usr/bin/env python3
"""Summary of geneaxis.py: per family mean over draws of the difference in stationary information on the species tree
(RED; IQ-TREE free branch lengths on the GTDB topology) and on the gene tree (rf2 with gene-tree branch lengths; IQ-TREE
free on the gene topology); paired differences; split agreement; log-likelihoods. usage: gene_summ.py out2 [seeds]"""
import sys, glob, os, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); rng = np.random.default_rng(1)
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; b = [rng.choice(x, len(x)).mean() for _ in range(4000)]
    return '%+6.2f (%+6.2f to %+6.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
root = sys.argv[1]; seeds = sys.argv[2].split(',') if len(sys.argv) > 2 else ['7101', '8101']
d = pd.concat([pd.read_csv(f, sep='\t') for s in seeds for f in glob.glob(os.path.join(root, 'axisG_s' + s, 'part_*.tsv')) if os.path.getsize(f) > 0])
for k in ('red', 'gene', 'iqfree', 'iqgene'): d[k] = d[k + '_D_t'] - d[k + '_D_m']
d['sg'] = (d.split_gene_t + d.split_gene_m) / 2; d['lr_red'] = np.log2(d.red_mu_t / d.red_mu_m); d['lr_gene'] = np.log2(d.gene_mu_t / d.gene_mu_m)
per = d.groupby('cog')[['red', 'gene', 'iqfree', 'iqgene', 'sg', 'lr_red', 'lr_gene', 'L']].mean()
print('%d family draws, %d families; splits of the species tree found in the gene tree: mean %.2f' % (len(d), len(per), per.sg.mean()))
for k, lab in (('red', 'rf2, species tree (RED)'), ('gene', 'rf2, gene tree'), ('iqfree', 'IQ-TREE free, species topology'), ('iqgene', 'IQ-TREE free, gene topology')):
    print('  %-32s %s  per column %.4f' % (lab, mci(per[k]), (per[k] / per.L).mean()))
print('  gene minus species: rf2 %s; IQ-TREE %s' % (mci(per.gene - per.red), mci(per.iqgene - per.iqfree)))
print('  log2 rate ratio: species %s, gene %s' % (mci(per.lr_red), mci(per.lr_gene)))
hi = per.sg >= per.sg.median()
print('  families whose gene trees agree more with the species tree (upper half): IQ-TREE gene minus species %s; lower half %s' % (mci(per.iqgene[hi] - per.iqfree[hi]), mci(per.iqgene[~hi] - per.iqfree[~hi])))

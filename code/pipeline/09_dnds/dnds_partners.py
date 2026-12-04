#!/usr/bin/env python3
"""Choose genomes of the same GTDB species as partners for dN/dS (cf. Bobay and Ochman 2018, strain pairs at dS 0.1 to 0.3).
usage: dnds_partners.py bac120_metadata.tsv.gz genomes.txt partners.tsv
For every species representative listed in genomes.txt that has other genomes in its species cluster, up to three of them with
CheckM2 completeness >= 90 and contamination <= 5: the one of best quality (completeness - 5 x contamination, then fewest contigs)
and two drawn at random (fixed seed) from the rest, so that the pairs cover a range of divergence. ASCII only."""
import sys, gzip, random, collections
want = set(open(sys.argv[2]).read().split()); f = gzip.open(sys.argv[1], 'rt'); h = f.readline().rstrip('\n').split('\t')
ia, ir, ic, ix, ig = [h.index(c) for c in ('accession', 'gtdb_genome_representative', 'checkm2_completeness', 'checkm2_contamination', 'contig_count')]
S = collections.defaultdict(list)
for l in f:
    p = l.rstrip('\n').split('\t')
    if p[ir] in want and p[ia] != p[ir]:
        try: c, x, g = float(p[ic]), float(p[ix]), int(p[ig])
        except ValueError: continue
        if c >= 90 and x <= 5: S[p[ir]].append((-(c - 5 * x), g, p[ia], c, x))
rng = random.Random(1); n = 0
with open(sys.argv[3], 'w') as o:
    o.write('rep\tpartner\tcompleteness\tcontamination\tcontigs\tchoice\n')
    for r in sorted(S):
        v = sorted(S[r]); pick = [(v[0], 'best')] + [(x, 'random') for x in rng.sample(v[1:], min(2, len(v) - 1))]
        for (q, g, a, c, x), why in pick: o.write('%s\t%s\t%.2f\t%.2f\t%d\t%s\n' % (r, a, c, x, g, why)); n += 1
print('representatives with partners', len(S), 'pairs', n)

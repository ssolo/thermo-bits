#!/usr/bin/env python3
"""dN and dS of GTDB species representatives against other genomes of the same species, fetched from NCBI.
usage: dnds_species.py extdir partners.tsv chunk nchunks outdir paml_src_dir core_kos.txt
For each pair (representative, partner) of this chunk: the partner assembly is downloaded from the NCBI genomes FTP site (curl),
genes are called with Prodigal (single mode, table 11), the single-copy KO genes of the representative (dnds_extract.sbatch) are
matched to the partner proteins by blastp (best hit, identity >= 70, query cover >= 80, second hit below 0.8 of the best bit
score, each partner gene used once), and each pair of genes is aligned as protein and threaded to codons as in dnds_pairs.py.
Per pair and gene set (all, core): Nei-Gojobori counts summed over genes, and PAML codeml (runmode -2, F3x4) and yn00 on the
concatenated codon alignment. Resume safe: pairs already in the output are skipped. Needs prodigal and blastp in PATH. ASCII only."""
import sys, os, glob, itertools, collections, re, subprocess, tempfile, gzip
import numpy as np, pyarrow.parquet as pq, pyarrow.compute as pc
from Bio import Align
from Bio.Align import substitution_matrices
B = 'TCAG'; AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = [a + b + c for a in B for b in B for c in B]; TR = dict(zip(COD, AA)); IDX = {c: i for i, c in enumerate(COD)}
def nsyn(c):
    s = 0.0
    for p in range(3):
        alt = [c[:p] + b + c[p + 1:] for b in B if b != c[p]]; ok = [a for a in alt if TR[a] != '*']
        if ok: s += sum(TR[a] == TR[c] for a in ok) / 3.0
    return s
SS = np.array([nsyn(c) if TR[c] != '*' else 0.0 for c in COD])
SD = np.zeros((64, 64)); ND = np.zeros((64, 64))
for i, a in enumerate(COD):
    for j, b in enumerate(COD):
        if i == j or TR[a] == '*' or TR[b] == '*': continue
        pos = [p for p in range(3) if a[p] != b[p]]; sd = nd = 0.0; npath = 0
        for perm in itertools.permutations(pos):
            cur = a; s = n = 0; bad = False
            for p in perm:
                nxt = cur[:p] + b[p] + cur[p + 1:]
                if TR[nxt] == '*': bad = True; break
                if TR[nxt] == TR[cur]: s += 1
                else: n += 1
                cur = nxt
            if not bad: sd += s; nd += n; npath += 1
        if npath: SD[i, j] = sd / npath; ND[i, j] = nd / npath
        else: ND[i, j] = len(pos)
def codons(d):
    d = d.upper(); n = len(d) // 3
    if len(d) % 3 or n < 30: return None
    c = [d[3 * i:3 * i + 3] for i in range(n)]
    if TR.get(c[-1]) == '*': c = c[:-1]
    return c
al = Align.PairwiseAligner(); al.mode = 'global'; al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -11; al.extend_gap_score = -1
al.target_end_gap_score = 0; al.query_end_gap_score = 0
CTL = "seqfile = aln.phy\noutfile = out\nnoisy = 0\nverbose = 0\nrunmode = -2\nseqtype = 1\nCodonFreq = 2\nmodel = 0\nNSsites = 0\nicode = 0\nfix_kappa = 0\nkappa = 2\nfix_omega = 0\nomega = 0.1\ncleandata = 1\n"
YCTL = "seqfile = aln.phy\noutfile = yout\nverbose = 0\nicode = 0\nweighting = 0\ncommonf3x4 = 0\n"
NUM = r'([-+0-9.eE]+|nan|inf)'
def run(sa, sb):
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, 'aln.phy'), 'w').write(' 2 %d\nA  %s\nB  %s\n' % (len(sa), sa, sb))
        open(os.path.join(d, 'codeml.ctl'), 'w').write(CTL); open(os.path.join(d, 'yn00.ctl'), 'w').write(YCTL)
        r = ['NA'] * 6; y = ['NA'] * 4
        try:
            subprocess.run([os.path.join(PAML, 'codeml'), 'codeml.ctl'], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, timeout=1200)
            m = re.search(r't=\s*' + NUM + r'\s+S=\s*' + NUM + r'\s+N=\s*' + NUM + r'\s+dN/dS=\s*' + NUM + r'\s+dN\s*=\s*' + NUM + r'\s+dS\s*=\s*' + NUM, open(os.path.join(d, 'out')).read())
            if m: r = list(m.groups())
        except Exception as e: print('codeml failed', e, flush=True)
        try:
            subprocess.run([os.path.join(PAML, 'yn00'), 'yn00.ctl'], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, timeout=600)
            t = open(os.path.join(d, 'yout')).read(); t = t[t.index('(B) Yang & Nielsen'):]
            m = re.search(r'\n\s*2\s+1\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s*\+-\s*' + NUM + r'\s+' + NUM, t)
            if m: g = m.groups(); y = [g[3], g[4], g[5], g[7]]
        except Exception as e: print('yn00 failed', e, flush=True)
    return r, y
def gc3(s): return sum(s[i] in 'GC' for i in range(2, len(s), 3)) / max(1, len(s) // 3)

ext, chunk, nch, outdir = sys.argv[1], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
PAML = os.path.abspath(sys.argv[6]); CORE = set(open(sys.argv[7]).read().split())
pairs = [l.split('\t')[:2] for l in open(sys.argv[2]) if not l.startswith('rep\t')]
ri = {r: i for i, r in enumerate(sorted({r for r, p in pairs}))}; mine = [(r, p) for r, p in pairs if ri[r] % nch == chunk]
out = os.path.join(outdir, 'pairs_%04d.tsv' % chunk); gout = os.path.join(outdir, 'genes_%04d.tsv' % chunk); done = set()
if os.path.exists(out): done = {tuple(l.split('\t')[:2]) for l in open(out)}
fail = os.path.join(outdir, 'fail_%04d.tsv' % chunk)
if os.path.exists(fail): done |= {tuple(l.rstrip('\n').split('\t')[:2]) for l in open(fail)}
mine = [x for x in mine if tuple(x) not in done]; print('pairs to do', len(mine), flush=True)
if not mine: sys.exit(0)
where = {}
for fn in sorted(glob.glob(os.path.join(ext, 'part_*.parquet'))):
    for a in pc.unique(pq.read_table(fn, columns=['acc'])['acc']).to_pylist(): where[a] = fn
G = {}; need = collections.defaultdict(set)
for r, p in mine:
    if r in where: need[where[r]].add(r)
for fn, accs in need.items():
    t = pq.read_table(fn, filters=[('acc', 'in', list(accs))]).to_pydict()
    for a, k, d in zip(t['acc'], t['kegg_ko'], t['dna_seq']): G.setdefault(a, {})[k] = d
def sh(cmd, d, timeout=900): return subprocess.run(cmd, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, timeout=timeout, text=True)
def fetch(acc, d):
    a = acc.split('_', 1)[1]; n = a.split('_')[1].split('.')[0]
    if not re.match(r'^GC[AF]_[0-9]{9}\.[0-9]+$', a): return None
    base = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/%s/%s/%s/%s/' % (a[:3], n[0:3], n[3:6], n[6:9])
    r = sh(['curl', '-s', '--retry', '3', '--max-time', '120', base], d, 400); names = sorted(set(re.findall(r'href="(' + re.escape(a) + r'_[A-Za-z0-9_.\-]+)/"', r.stdout)))
    if not names: return None
    sh(['curl', '-s', '--retry', '3', '--max-time', '600', '-o', 'g.fna.gz', base + names[0] + '/' + names[0] + '_genomic.fna.gz'], d, 2000)
    try:
        with gzip.open(os.path.join(d, 'g.fna.gz'), 'rt') as f, open(os.path.join(d, 'g.fna'), 'w') as o:
            for l in f: o.write(l)
    except Exception: return None
    return os.path.join(d, 'g.fna')
def fasta(fn):
    S = {}; k = None
    for l in open(fn):
        if l[0] == '>': k = l[1:].split()[0]; S[k] = []
        elif k: S[k].append(l.strip())
    return {k: ''.join(v) for k, v in S.items()}
def gc3(s): return sum(s[i] in 'GC' for i in range(2, len(s), 3)) / max(1, len(s) // 3)
for r, p in mine:
    with tempfile.TemporaryDirectory() as d:
        why = ''
        try:
            A = G.get(r)
            if not A: why = 'no_rep_genes'
            elif fetch(p, d) is None: why = 'download'
            else:
                sh(['prodigal', '-i', 'g.fna', '-d', 'cds.fna', '-o', 'gff', '-q'], d, 3000)
                P = fasta(os.path.join(d, 'cds.fna')) if os.path.exists(os.path.join(d, 'cds.fna')) else {}
                if len(P) < 200: why = 'prodigal'
        except Exception as e: why = 'error_' + type(e).__name__
        if why:
            open(fail, 'a').write('%s\t%s\t%s\n' % (r, p, why)); print(r, p, 'FAILED', why, flush=True); continue
        CA = {}
        for ko, dna in A.items():
            c = codons(dna)
            if c is None: continue
            pa = ''.join(TR.get(x, 'X') for x in c)
            if '*' not in pa: CA[ko] = (c, pa)
        CB = {}
        for k, dna in P.items():
            c = codons(dna)
            if c is None: continue
            pb = ''.join(TR.get(x, 'X') for x in c)
            if '*' not in pb: CB[k] = (c, pb)
        open(os.path.join(d, 'q.faa'), 'w').write(''.join('>%s\n%s\n' % (k, v[1]) for k, v in CA.items()))
        open(os.path.join(d, 't.faa'), 'w').write(''.join('>%s\n%s\n' % (k, v[1]) for k, v in CB.items()))
        sh(['makeblastdb', '-in', 't.faa', '-dbtype', 'prot', '-out', 'tdb'], d)
        b = sh(['blastp', '-task', 'blastp-fast', '-query', 'q.faa', '-db', 'tdb', '-evalue', '1e-10', '-max_target_seqs', '3', '-max_hsps', '1', '-outfmt', '6 qseqid sseqid pident qcovs bitscore', '-num_threads', '1'], d, 6000)
        H = collections.defaultdict(list)
        for l in b.stdout.splitlines():
            q, s, pid, qc, bs = l.split('\t'); H[q].append((float(bs), s, float(pid), float(qc)))
        M = {}
        for q, v in H.items():
            v.sort(reverse=True)
            if v[0][2] >= 70 and v[0][3] >= 80 and (len(v) < 2 or v[1][0] < 0.8 * v[0][0]): M[q] = v[0][1]
        used = collections.Counter(M.values()); M = {q: s for q, s in M.items() if used[s] == 1}
        Pc = {'all': [[], [], 0, np.zeros(4)], 'core': [[], [], 0, np.zeros(4)]}; rows = []
        for ko in sorted(M):
            (ca, pa), (cb, pb) = CA[ko], CB[M[ko]]
            if min(len(pa), len(pb)) < 0.7 * max(len(pa), len(pb)): continue
            if pa == pb: ia = ib = np.arange(len(pa))
            else:
                x = al.align(pa, pb)[0].aligned
                if len(x[0]) == 0: continue
                ia = np.concatenate([np.arange(s, e) for s, e in x[0]]); ib = np.concatenate([np.arange(s, e) for s, e in x[1]])
            if len(ia) < 0.7 * max(len(pa), len(pb)): continue
            keep = [(ca[i], cb[j]) for i, j in zip(ia, ib) if ca[i] in IDX and cb[j] in IDX]
            if len(keep) < 30: continue
            ua = np.array([IDX[u] for u, v in keep]); ub = np.array([IDX[v] for u, v in keep])
            cnt = np.array([(SS[ua].sum() + SS[ub].sum()) / 2, 0, SD[ua, ub].sum(), ND[ua, ub].sum()]); cnt[1] = 3 * len(keep) - cnt[0]
            rows.append('%s\t%s\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\n' % (r, p, ko, len(keep), cnt[0], cnt[1], cnt[2], cnt[3]))
            for key in (('all', 'core') if ko in CORE else ('all',)):
                Pc[key][0].append(''.join(u for u, v in keep)); Pc[key][1].append(''.join(v for u, v in keep)); Pc[key][2] += 1; Pc[key][3] += cnt
        res = []
        for key in ('all', 'core'):
            if Pc[key][2] < 10: continue
            sa, sb = ''.join(Pc[key][0]), ''.join(Pc[key][1]); c = Pc[key][3]
            cm, yn = run(sa, sb) if sa != sb else (['0', 'NA', 'NA', 'NA', '0', '0'], ['NA', 'NA', '0', '0'])
            res.append('\t'.join([r, p, key, str(Pc[key][2]), str(len(sa) // 3), '%.4f' % gc3(sa), '%.4f' % gc3(sb)] + ['%.2f' % x for x in c] + cm + yn) + '\n')
        if not res:
            open(fail, 'a').write('%s\t%s\tfew_genes\n' % (r, p)); print(r, p, 'FAILED few_genes', len(M), flush=True); continue
        open(gout, 'a').write(''.join(rows)); open(out, 'a').write(''.join(res)); print(r, p, 'genes', Pc['all'][2], Pc['core'][2], flush=True)

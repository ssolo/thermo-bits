#!/usr/bin/env python3
"""Writes notebooks/thermo_bits.ipynb (not executed). The notebook runs every figure script of the repository
unchanged, shows every generated table, and works through one counts estimate and one tree fit.
usage:  python3 notebooks/build_notebook.py
        python3 -m jupyter nbconvert --to notebook --execute --inplace notebooks/thermo_bits.ipynb
ASCII only in the code cells."""
import os, nbformat
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = []
def md(s): CELLS.append(new_markdown_cell(s.strip('\n')))
def code(s):
    s = s.strip('\n'); assert all(ord(c) < 128 for c in s), 'non-ASCII in a code cell'; CELLS.append(new_code_cell(s))

# =====================================================================================================================
md(r"""
# The information that selection maintains in bacterial proteins rises with growth temperature

### A notebook that reproduces every figure and every generated table of the paper

G. J. Szöllősi. Repository `thermo-bits`.

This notebook goes through the paper in its own order. We first look at the data, then at the quantity that is
measured, and then at each of the three figures of the main text, the ten figures of the SI Appendix and the nine SI
tables that are written by code. Two worked examples show how the numbers behind the figures come about: the estimate
from amino acid counts for one family, computed here step by step, and one fit of a substitution model with free
branch lengths, rerun here with IQ-TREE and compared with the value stored in the repository. The last section
describes the steps on the cluster that lead from the public databases to the tables that the figures read.

Three rules hold throughout.

1. Every figure is drawn by the script of the repository, unchanged, with the arguments of `run_all.sh`. The notebook
   starts the script as a separate process, shows what it prints, and shows the PNG that it writes to `figures/`.
2. A number that appears in the text of the notebook is either printed by a neighbouring code cell or is quoted from
   the LaTeX source of the paper, in which case we name the place.
3. The notebook writes only to `figures/` (the figure scripts do) and to a temporary directory. It does not change
   `data/`, `results/`, `tables/` or `code/`.

Section, figure, table and equation numbers of the SI Appendix are those printed in the compiled SI (taken from its
`.aux` file). Section titles are those of the LaTeX source.
""")

md(r"""
## 0. Setup and a map of the repository

The first cell finds the root of the repository from the location of the notebook, so that no path of a particular
machine is needed, and defines four helpers that the rest of the notebook uses: `run_fig` runs one figure script,
`show_png` displays the figure it wrote, `show_table` displays one generated LaTeX table as a data frame, and
`mean_ci` is the bootstrap over families that the paper uses for its intervals.
""")

code(r"""
# ---- imports: the Python standard library, numpy, pandas, matplotlib (see requirements.txt)
import os, sys, io, re, json, gzip, glob, time, zlib, shutil, random, argparse, tempfile, subprocess, collections, atexit
from pathlib import Path
import numpy as np, pandas as pd
import warnings; warnings.simplefilter('ignore', FutureWarning)   # pandas notices about future defaults of concat
import matplotlib.pyplot as plt
from IPython.display import display, Image, Markdown
%matplotlib inline
sys.dont_write_bytecode = True            # importing repository modules must not leave __pycache__ under code/
pd.set_option('display.width', 200); pd.set_option('display.max_columns', 40); pd.set_option('display.max_colwidth', 60)
T_START = time.time()

# ---- root of the repository: the directory above notebooks/ (or THERMO_BITS_ROOT, as code/paths.py)
def find_root():
    if os.environ.get('THERMO_BITS_ROOT'): return Path(os.environ['THERMO_BITS_ROOT']).resolve()
    for p in [Path.cwd().resolve()] + list(Path.cwd().resolve().parents):
        if (p / 'run_all.sh').exists() and (p / 'code' / 'paths.py').exists(): return p
    raise RuntimeError('start the notebook from inside the repository')
ROOT = find_root(); os.chdir(ROOT)        # from here on every path is relative to the root of the repository

# ---- a temporary directory for everything the notebook writes itself (removed when the kernel stops)
TMP = Path(tempfile.mkdtemp(prefix='thermo_bits_nb_')); atexit.register(shutil.rmtree, TMP, True)
# figS_rate.py and figS1.py expect one directory that holds the run directories of two result folders (as on the
# cluster). run_all.sh builds it from symbolic links, and so do we.
LINKS = TMP / 'links'; LINKS.mkdir()
for d in sorted(glob.glob('results/ratefit/out2_deigo/*')) + sorted(glob.glob('results/ratefit/out2_sims_fits/*')):
    os.symlink(os.path.abspath(d), LINKS / os.path.basename(d))

def scrub(s):
    # remove machine-specific paths from text that is shown in the notebook
    return s.replace(str(LINKS), '<links>').replace(str(TMP), '<tmp>').replace(str(ROOT), '.')

# ---- environment of the figure scripts: exactly that of run_all.sh
ENV = {k: v for k, v in os.environ.items()
       if k not in ('WINDOWS_SRC', 'WINDOWS_JSON', 'WINDOWS_ALL_JSON', 'WIN4_JSON', 'WIN4_CAT', 'SI_OUT', 'PANEL_LETTERS')}
ENV.update(PYTHONWARNINGS='ignore', MPLBACKEND='Agg', PYTHONDONTWRITEBYTECODE='1')

def run_fig(script, *args):
    # run code/figures/<script> unchanged, from the root of the repository, and return what it prints
    t0 = time.time()
    r = subprocess.run([sys.executable, 'code/figures/' + script] + [str(a) for a in args], cwd=ROOT, env=ENV, capture_output=True, text=True)
    if r.returncode != 0: raise RuntimeError(scrub(r.stderr)[-2000:])
    print('python3 code/figures/%s %s   (%.0f s)' % (script, scrub(' '.join(str(a) for a in args)), time.time() - t0))
    return scrub(r.stdout)

def show_png(stem, width=1300):
    # display figures/<stem>.png, reduced to a moderate width so that the notebook stays small
    from PIL import Image as PILImage
    im = PILImage.open('figures/%s.png' % stem)
    if im.width > width: im = im.resize((width, round(im.height * width / im.width)), getattr(PILImage, 'Resampling', PILImage).LANCZOS)
    b = io.BytesIO(); im.save(b, format='PNG', optimize=True); display(Image(data=b.getvalue()))

def mean_ci(x, B=4000, seed=1):
    # mean over families with a 95% bootstrap interval over families (as code/figures/ratefit_pool.py: mci)
    r = np.random.default_rng(seed); x = np.asarray(x, float); x = x[np.isfinite(x)]
    b = [r.choice(x, len(x)).mean() for _ in range(B)]
    return x.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)

# ---- numbers of the SI tables and sections as printed (from thermo_bits_pnas_SI.aux), for cross references
SI_TAB = {'tab:designs': 'S1', 'tab:sim': 'S2', 'tab:rate': 'S3', 'tab:axis': 'S4', 'tab:hb': 'S5', 'tab:windows': 'S6',
          'tab:winexcess': 'S7', 'tab:winrates': 'S8', 'tab:draws': 'S9', 'tab:jack': 'S10', 'tab:meso': 'S11',
          'tab:wall': 'S12', 'tab:tmrel': 'S13', 'tab:rates': 'S14', 'tab:ratesim': 'S15'}
SI_SEC = {'si:data': 'S1', 'si:counts': 'S2', 'si:rate': 'S3', 'si:windows': 'S4', 'si:model': 'S5', 'si:lineagerate': 'S6',
          'si:sites': 'S7', 'si:cov': 'S8'}

def detex(s):
    # LaTeX of a table cell or caption -> plain ASCII text
    s = re.sub(r'Table~\\ref\{([^}]*)\}', lambda m: 'Table ' + SI_TAB.get(m.group(1), '?'), s)
    s = re.sub(r'Sec\.~\\ref\{([^}]*)\}', lambda m: 'section ' + SI_SEC.get(m.group(1), '?'), s)
    s = re.sub(r'\\cite\{([^}]*)\}', r'[\1]', s); s = re.sub(r'\\(emph|mathrm|text)\{([^}]*)\}', r'\2', s)
    for a, b in ((r'\,$^\circ$C', ' deg C'), (r'$^\circ$C', ' deg C'), (r'^\circ', ' deg '), (r'\Delta\Delta G', 'ddG'), (r'\Delta\D', 'Delta D'),
                 (r'\D', 'D'), (r'\gamma', 'gamma'), (r'\sigma', 'sigma'), (r'\chi^2', 'chi2'), (r'\ge', '>='), (r'\pm', '+/-'), (r'\%', '%'),
                 (r'\kcal', ' kcal/mol'), (r'\,', ' '), ('\\ ', ' '), ('~', ' '), ('$', ''), ('--', '-'), ('{', ''), ('}', '')):
        s = s.replace(a, b)
    return re.sub(r'\s+', ' ', s).strip()

def tex_rows(body):
    # rows of a LaTeX tabular: split on the row separator, expand \multicolumn over the columns it spans
    rows = []
    for r in re.split(r'\\\\', body):
        r = r.replace('\\hline', '').strip()
        if not r: continue
        cells = []
        for c in r.split('&'):
            m = re.match(r'\s*\\multicolumn\{(\d+)\}\{[^}]*\}\{(.*)\}\s*$', c, re.S)
            cells += [detex(m.group(2))] * int(m.group(1)) if m else [detex(c)]
        rows.append(cells)
    return rows

def show_table(name, columns=None):
    # tables/<name>.tex as written by code/analysis: caption as text, body as a data frame
    s = open('tables/%s.tex' % name).read()
    cap = re.search(r'\\caption\{(.*)\}\s*\\label', s, re.S); lab = re.search(r'\\label\{([^}]*)\}', s)
    if cap: display(Markdown('**SI Table %s** (`tables/%s.tex`). %s' % (SI_TAB.get(lab.group(1), '?'), name, detex(cap.group(1)))))
    m = re.search(r'\\begin\{tabular\}\{[^}]*\}(.*)\\end\{tabular\}', s, re.S)
    if m:
        head, body = m.group(1).split('\\hline', 1); H = tex_rows(head); R = tex_rows(body); n = max(len(r) for r in R)
        columns = [' '.join(dict.fromkeys(h[j] for h in H if j < len(h) and h[j])) for j in range(n)]   # header lines joined per column
    else:
        R = tex_rows(s)                                                # a file of rows only
    d = pd.DataFrame([r + [''] * (len(columns) - len(r)) for r in R], columns=columns)
    display(d.style.hide(axis='index')); return d

print('python %s, numpy %s, pandas %s' % (sys.version.split()[0], np.__version__, pd.__version__))
print('repository root found: %s' % ROOT.name)
""")

md(r"""
The repository has one directory per kind of object. The next cell lists them with the number of files they hold, and
then shows the rows of `docs/provenance_map.tsv` that concern figures and tables. This file is the index of the
repository: for every figure, table and analysis product it names the script, the inputs, and where the inputs were
computed (on a laptop from files of the repository, or on a cluster by a step of `code/pipeline`).

| directory | content |
|---|---|
| `data/` | genome table, lists of families, the reference tree with RED, the bank of 64 site profiles, small inputs of single figures, one test alignment |
| `results/` | what the cluster runs returned (`counts`, `ratefit`, `plm`, `dnds`) and what the analysis layer computes from it (`analysis`) |
| `code/pipeline/` | the steps run on the clusters, `01_genomes` to `09_dnds`, each with a README |
| `code/analysis/` | the analysis layer: from `results/` to the numbers of the text and the generated tables |
| `code/figures/` | one script per figure |
| `tables/` | the nine SI tables written by `code/analysis` |
| `figures/` | the figures, as PDF and PNG |
| `docs/` | `PORT_REPORT.md`, `provenance_map.tsv`, `SOFTWARE.md` |
| `run_all.sh` | runs the analysis layer and every figure script, in order |
""")

code(r"""
# number of files below each top-level directory
for d in ('data', 'results', 'code/pipeline', 'code/analysis', 'code/figures', 'tables', 'figures', 'docs'):
    print('%-15s %6d files' % (d, sum(len(f) for _, _, f in os.walk(d))))

# the provenance map: one row per figure, table and analysis product
PROV = pd.read_csv('docs/provenance_map.tsv', sep='\t')
print('\nrows of docs/provenance_map.tsv:', len(PROV))
display(PROV[PROV.paper_item.str.startswith(('Fig', 'SI fig', 'SI table'))][['paper_item', 'label', 'script', 'produced_on']].style.hide(axis='index'))

def provenance(label):
    # the row of the provenance map for one figure or table, printed in full
    r = PROV[PROV.label.str.contains(label, regex=False)].iloc[0]
    for k in ('paper_item', 'label', 'script', 'inputs', 'produced_on'): print('%-12s %s' % (k, r[k]))
""")

# =====================================================================================================================
md(r"""
## 1. The data

*Main text: Materials and Methods, "Genomes, families and temperatures". SI Appendix: section S1, "Data: genomes,
families and growth temperatures".*

Genomes and proteins are those of the Genome Taxonomy Database (GTDB). Each genome has an optimal growth temperature
that is either measured (BacDive and TEMPURA, as compiled for Koldaeva et al.) or predicted from gene content. The
comparison is between thermophiles and mesophiles (20 to 40 °C), and the unit that is compared is a protein family: a
root-level group of eggNOG of 70 to 250 residues, about one domain, that is single copy in the genomes used.

Two tables of the repository hold this. `data/genomes/master_genomes.tsv.gz` has one row per genome with taxonomy,
quality, growth temperatures and the covariates of SI section S8. `data/families/families_<set>.tsv` has one row per
family for each of three sets of genomes: bacteria with predicted temperatures (the set of the main analysis),
bacteria with measured temperatures, and archaea. The columns are described in `DATA.md`.
""")

code(r"""
# the genome table: one row per genome
G = pd.read_csv('data/genomes/master_genomes.tsv.gz', sep='\t', low_memory=False)
print('genomes in the table: %d (%s)' % (len(G), ', '.join('%s %d' % kv for kv in G.domain.value_counts().items())))
print('flags: in_predicted_set %d, in_measured_set %d, has_covariates %d' % (G.in_predicted_set.sum(), G.in_measured_set.sum(), G.has_covariates.sum()))
display(G[['acc', 'domain', 'phylum', 'order', 'genus', 'completeness', 'contamination', 'ogt_pred', 'sd_splits', 'ogt_measured', 'class_predicted', 'in_predicted_set']].head())

# measured temperatures: bacterial genomes that meet the limits of the Methods (at least 90% complete, at most 5% contamination)
meas = G[(G.in_measured_set == 1) & (G.domain == 'Bacteria')]
print('bacterial genomes with a measured temperature: %d, of which at least 90%% complete with at most 5%% contamination: %d'
      % (len(meas), ((meas.completeness >= 90) & (meas.contamination <= 5)).sum()))
""")

md(r"""
The last line reproduces the number of measured bacterial genomes given in the Methods ("Genomes, families and
temperatures") and in SI section S1.

The main analysis uses predicted temperatures, which reach many more lineages. The set contains one genome per genus
and temperature class (flag `in_predicted_set`). SI section S1, paragraph "Genomes by growth temperature", gives the
number of bacterial genomes and phyla in each range of predicted temperature. The next cell computes them from the
table. Classes are defined on the temperature with one decimal, as it is written in the headers of the alignments
(two decimals in the genome list of the pipeline, one in the header), which is why the cell rounds in two steps. The
column `SI S1` holds the numbers as typed in the SI text, entered here by hand for comparison.
""")

code(r"""
# bacterial genomes of the predicted set, and their temperature as the sampler of the fits sees it
B = G[(G.in_predicted_set == 1) & (G.domain == 'Bacteria')].copy()
B['t1'] = B.ogt_pred.map(lambda x: float('%.1f' % float('%.2f' % x)))
print('bacterial genomes with a predicted temperature: %d, from %.1f to %.1f deg C' % (len(B), B.t1.min(), B.t1.max()))

# ranges of SI section S1 (mesophiles: both limits included, hence 40.05), with the numbers typed in the SI text
si_s1 = {'20 to 40': (20395, 105), 'above 40, below 50': (0, 0), '50 and above': (3266, 126), '50 to 55': (1531, 97), '55 to 60': (996, 86),
         '60 to 65': (495, 56), '65 to 70': (158, 31), '70 and above': (86, 19)}
rows = []
for name, lo, hi in (('20 to 40', 20, 40.05), ('above 40, below 50', 40.05, 50), ('50 and above', 50, 1e9), ('50 to 55', 50, 55),
                     ('55 to 60', 55, 60), ('60 to 65', 60, 65), ('65 to 70', 65, 70), ('70 and above', 70, 1e9)):
    s = B[(B.t1 >= lo) & (B.t1 < hi)]
    rows.append(dict(range_degC=name, genomes=len(s), phyla=s.phylum.nunique(), mean_T=round(s.ogt_pred.mean(), 1) if len(s) else np.nan,
                     SI_S1_genomes=si_s1[name][0], SI_S1_phyla=si_s1[name][1]))
bins = pd.DataFrame(rows); bins['agrees'] = (bins.genomes == bins.SI_S1_genomes) & (bins.phyla == bins.SI_S1_phyla)
display(bins.style.hide(axis='index'))
""")

md(r"""
The set has no genome predicted above 40 and below 50 °C. This is a property of how the set was built (one genome per
genus and temperature class, with the classes of `DATA.md`), and it is the reason why the coolest window of growth
temperature in the paper starts at 50 °C.

The families of the three sets follow. `DATA.md` gives their number and the number of sequences, and the cell prints
both from the tables.
""")

code(r"""
# the families: one row per family (root-level group of eggNOG), per set of genomes
FAM = {s: pd.read_csv('data/families/families_%s.tsv' % s, sep='\t') for s in ('predicted_bacteria', 'measured_bacteria', 'archaea')}
for s, d in FAM.items():
    print('%-20s %4d families, %7d sequences, median length %d to %d residues' % (s, len(d), d.n_seq.sum(), d.medlen.min(), d.medlen.max()))
display(FAM['predicted_bacteria'].head())
""")

md(r"""
### Two illustrations of the temperatures (drawn by the notebook, not figures of the paper)

The left panel is the histogram of the predicted growth temperatures of the bacterial genomes of the set, with the
mesophile range and the five windows of the paper marked. The right panel compares predicted with measured
temperatures for the genomes of the table that have both.

The right panel must not be taken as the error of the predictor. The column `ogt_pred` is the mean of ten models, and
a genome with a measured temperature was in the training set of most of them. The error on held-out genomes is the
one quoted in the paper ($r=0.83$, mean absolute error 5 K, Methods and SI section S1). It is computed by
`code/pipeline/02_ogt` and reported in its README, where every genome is predicted only by the models that did not
see it.
""")

code(r"""
# NOTEBOOK-ONLY ILLUSTRATION, not a figure of the paper
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
# left: predicted temperatures of the 23,661 bacterial genomes of the set
ax[0].hist(B.ogt_pred, bins=np.arange(20, 86, 1.0), color='0.45')
ax[0].axvspan(20, 40, color='tab:blue', alpha=0.12, lw=0)
for lo in (50, 55, 60, 65, 70): ax[0].axvline(lo, color='tab:orange', lw=0.8)
ax[0].set_yscale('log'); ax[0].set_xlabel('predicted growth temperature (deg C)'); ax[0].set_ylabel('genomes per degree')
ax[0].set_title('notebook only: genomes of the set (blue: mesophiles, lines: windows)', fontsize=9)
# right: predicted against measured, for the genomes that have both (in-sample for most of the ten models, see the text)
both = G[G.ogt_measured.notna() & G.ogt_pred.notna()]
ax[1].scatter(both.ogt_measured, both.ogt_pred, s=3, alpha=0.3, color='0.3', lw=0); ax[1].plot([0, 105], [0, 105], color='k', lw=0.6)
ax[1].set_xlabel('measured growth temperature (deg C)'); ax[1].set_ylabel('predicted (deg C)')
ax[1].set_title('notebook only: %d genomes with both (not held out)' % len(both), fontsize=9)
fig.tight_layout(); plt.show()
print('genomes with both temperatures: %d (%s)' % (len(both), ', '.join('%s %d' % kv for kv in both.domain.value_counts().items())))
""")

# =====================================================================================================================
md(r"""
## 2. The quantity that is measured

*Main text: introduction and Results, "A higher stability requirement is paid for in information" and "Stationary
information in windows of growth temperature". SI Appendix: sections S2, S3 and S5.*

### Information maintained by selection

The paper starts from the stationary distribution of a population in which mutations are rare. The genotype that a
population of effective size $N$ carries is, over long times, distributed as $\psi\propto\varphi\,e^{2Nw}$, where
$\varphi$ is the distribution that mutation alone would produce and $w$ is log fitness. This distribution maximizes
the free fitness (main text, Eq. 1)

$$F=\langle w\rangle_\psi-\frac{1}{2N}\,\mathcal{D},\qquad \mathcal{D}=D_{\mathrm{KL}}(\psi\,\|\,\varphi).$$

$\mathcal{D}$ is the information that selection maintains: the Kullback-Leibler divergence of the distribution of
sequences under selection from the distribution without it. If a fraction $q$ of the sequences that mutation produces
has the selected phenotype and selection is strong, then $\mathcal{D}=\ln(1/q)$, the logarithm of how rare the
phenotype is. For a reader used to substitution models: $\psi$ is what the stationary frequencies of a site-specific
model describe, and $\mathcal{D}$ measures how far they are from frequencies that carry no constraint.

### What stability predicts

Let $G$ be the free energy of unfolding of a domain, and let a random substitution change it by $\delta$ with mean
$-h$ and variance $\sigma^2$, independently of $G$. Under mutation alone the density of sequences then falls
exponentially toward stable sequences (main text, Eq. 2),

$$\varphi(G)\propto e^{-\gamma G},\qquad \langle e^{\gamma\delta}\rangle=1,\qquad\gamma\simeq\frac{2h}{\sigma^2}.$$

With $h=1$ kcal/mol and $\sigma=1.7$ kcal/mol the text gives $\gamma=0.69$ per kcal/mol, about one bit per kcal/mol.
If fitness depends on $G$ only through the margin above a required stability, two classes of lineages whose domains
differ in stability by $\Delta\Delta G$ at a common temperature differ in information by (Eq. 3)

$$\Delta\mathcal{D}=\gamma\,\Delta\Delta G ,$$

and the difference in stability follows from the entropy of unfolding $\Delta S(T)$ between the two melting
temperatures $T_1$ and $T_2$ (Eq. 4),

$$\Delta\Delta G=\int_{T_1}^{T_2}\Delta S(T)\,dT .$$

The Methods ("Stability model") give the entropy per residue that is used, $\Delta s(T)=16.8+62\ln(T/385\,\mathrm{K})$
in J K$^{-1}$ mol$^{-1}$, with $\Delta S=L\,\Delta s$ for a domain of $L$ residues. Fig. 1 draws this prediction and
section 3 below evaluates it.

### Two estimators

The simplest estimate treats the $n$ sequences of a class as independent draws from $\psi$ and counts the residues of
each column of the alignment (Eq. 5),

$$\mathcal{D}_{\mathrm{sites}}=\sum_{i=1}^{L}\sum_a\hat\psi_i(a)\log_2\frac{\hat\psi_i(a)}{\varphi(a)},$$

with $\hat\psi_i(a)$ the frequency of amino acid $a$ in column $i$ and $\varphi$ the amino acid composition of the
class. We call this the counts. Sequences of a class can be alike because few sequences are allowed, or because few
substitutions separate them, and the counts cannot tell the two apart. The second estimator therefore fits a
substitution model on the tree of the sampled genomes. A column draws one of 64 amino acid profiles $P_k$ with
weights $w_{ck}$ that are free in each class $c$, and the stationary information of the class is (Eq. 6)

$$\mathcal{D}_c=L\sum_kw_{ck}\,D_{\mathrm{KL}}(P_k\|\varphi_c),$$

in bits, with $\varphi_c$ the composition of the class sample of the family. The *excess* of a family is the
difference $\mathcal{D}_t-\mathcal{D}_m$ between its thermophile and its mesophile sample. The paper reports the mean
of the excess over families with a 95% bootstrap interval over families. Section 5 of this notebook reruns one such
fit. Here we work through the counts.

### Worked example: the counts for one family

The script `code/pipeline/05_counts/analyze.py` computes the counts for the permutation control and for the SI
figures of section S2 (Methods, "Counts": $n=8$ genomes per class, 200 random draws of lineages). The repository
ships one alignment for tests, `data/testaln/COG0290.aln`. The header of each sequence holds the genome accession,
its growth temperature, a class letter, and the phylum, order and genus.
""")

code(r"""
# read one alignment exactly as analyze.py does: header fields split on '|', residues as integers 0..19, anything else 20
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}
def read(fn):
    H, S = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip().split('|')); S.append([])
        else: S[-1].append(l.strip())
    A = np.array([[IDX.get(c, 20) for c in ''.join(s).upper()] for s in S], dtype=np.int8)
    return H, A
ALN = 'data/testaln/COG0290.aln'
H, A = read(ALN)
print('sequences %d, alignment columns %d' % A.shape)
print('first header:', '|'.join(H[0]), '  (accession | temperature | class | phylum | order | genus)')
cl = collections.Counter(h[2] for h in H)
print('class letters:', dict(cl))
for letter in sorted(cl):
    t = [float(h[1]) for h in H if h[2] == letter]; print('  %s: %5d sequences, %.1f to %.1f deg C' % (letter, len(t), min(t), max(t)))
""")

md(r"""
`analyze.py` takes the letters `T` and `H` together as thermophiles and `M` as mesophiles (the temperature ranges of
each letter are printed above). The estimate then has four steps, which the next cell carries out with the code of
`analyze.py`, restated so that every step can be seen.

1. *Background.* The composition $\varphi$ of each class is the frequency of the 20 amino acids over all sequences of
   the class. In the paper it is pooled over all families of the run. Here there is one family, so it is the
   composition of this family, and the result cannot equal the row stored in `results/counts`.
2. *Columns.* Columns with a gap fraction of 0.2 or more are left out.
3. *One draw.* Eight orders are drawn among the thermophiles and one genome from each. The mesophile sample
   reproduces the number of orders per phylum of the thermophile sample, and a second, independent mesophile sample
   with the same profile serves as control. Columns with more than one gap in any of the three samples are left out.
4. *Average.* For every sample the divergence of Eq. 5 is averaged over columns, and the result is averaged over 200
   draws. The excess of the family is the difference between thermophiles and mesophiles times the number of columns,
   and the control is the difference between the two mesophile samples.
""")

code(r"""
# the functions of code/pipeline/05_counts/analyze.py, restated line by line (same order of calls to the random generator)
def groups(H, bins):                                    # rows of one class, as phylum -> order -> list of rows
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    for i, h in enumerate(H):
        if h[2] in bins: g[h[3]][h[4]].append(i)
    return g
def sample_hot(g, n):                                   # n orders at random, one genome from each
    orders = [(p, o) for p in g for o in g[p]]
    if len(orders) < n: return None, None
    ch = random.sample(orders, n)
    prof = sorted(collections.Counter(p for p, o in ch).values(), reverse=True)      # orders per phylum, e.g. [2, 1, 1, 1, 1, 1, 1]
    return [random.choice(g[p][o]) for p, o in ch], prof
def sample_prof(g, prof):                               # a sample with the same number of orders per phylum
    used, rows = set(), []
    for c in prof:
        cand = [p for p in g if p not in used and len(g[p]) >= c]
        if not cand: return None
        p = random.choice(cand); used.add(p)
        for o in random.sample(sorted(g[p]), c): rows.append(random.choice(g[p][o]))
    return rows
def stats(A, rows, cols, b):                            # per column: entropy, divergence from the background b (Eq. 5), usable or not
    sub = A[rows][:, cols]; n = len(rows)
    Hs = np.zeros(len(cols)); KL = np.zeros(len(cols)); okc = np.ones(len(cols), bool)
    for j in range(len(cols)):
        c = np.bincount(sub[:, j], minlength=21)
        if c[20] > 1: okc[j] = False; continue          # more than one gap in the sample: column not used
        p = c[:20] / c[:20].sum(); nz = p > 0           # psi_hat of the column
        Hs[j] = -(p[nz] * np.log2(p[nz])).sum()
        KL[j] = (p[nz] * np.log2(p[nz] / b[nz])).sum()  # sum_a psi_hat(a) log2(psi_hat(a) / phi(a))
    return Hs, KL, okc

# step 1: background composition of each class (here from this one family)
bg = {}
for name, bins in (('hot', 'TH'), ('meso', 'M')):
    rows = [i for i, h in enumerate(H) if h[2] in bins]
    v = np.bincount(A[rows].ravel(), minlength=21)[:20].astype(float); bg[name] = v / v.sum()
print('entropy of the background (bits): thermophiles %.4f, mesophiles %.4f' % tuple(-(bg[k] * np.log2(bg[k])).sum() for k in ('hot', 'meso')))

# step 2: columns with a gap fraction below 0.2
cols = np.where((A == 20).mean(0) < 0.2)[0]
print('columns kept: %d of %d' % (len(cols), A.shape[1]))

# steps 3 and 4: 200 draws with the seed of analyze.py
random.seed(1); N_PER, R = 8, 200
gh, gm = groups(H, 'TH'), groups(H, 'M'); acc = []
for r in range(R * 5):
    if len(acc) >= R: break
    rh, prof = sample_hot(gh, N_PER)
    if rh is None: break
    r1 = sample_prof(gm, prof); r2 = sample_prof(gm, prof)
    if r1 is None or r2 is None: continue
    a = stats(A, rh, cols, bg['hot']); b = stats(A, r1, cols, bg['meso']); c = stats(A, r2, cols, bg['meso'])
    ok = a[2] & b[2] & c[2]                             # columns usable in all three samples
    if ok.sum() < 40: continue
    acc.append((ok.sum(), a[1][ok].mean(), b[1][ok].mean(), c[1][ok].mean(), np.mean([float(H[i][1]) for i in rh]), np.mean([float(H[i][1]) for i in r1])))
acc = np.array(acc); m = acc.mean(0); Lc = round(m[0])
print('last draw: orders per phylum %s' % prof)
print('draws accepted: %d, columns used (mean): %d' % (len(acc), Lc))
print('divergence per column (bits): thermophiles %.4f, mesophiles %.4f, second mesophile sample %.4f' % (m[1], m[2], m[3]))
print('mean growth temperature of the samples: thermophiles %.1f, mesophiles %.1f deg C' % (m[4], m[5]))
print('counts per domain: thermophiles %.1f bits, mesophiles %.1f bits' % (m[1] * Lc, m[2] * Lc))
print('excess of this family: %+.2f bits; control (mesophiles against mesophiles): %+.2f bits' % ((m[1] - m[2]) * Lc, (m[2] - m[3]) * Lc))
ex = (acc[:, 1] - acc[:, 2]) * acc[:, 0]
print('single draws: excess from %+.1f to %+.1f bits, standard deviation %.1f bits' % (ex.min(), ex.max(), ex.std()))
""")

md(r"""
The excess of a single family in a single draw scatters by tens of bits (last line). This is why the paper averages
every family over draws and then reports means or medians over several hundred families.

The next cell checks the restated code against the script itself. It runs `analyze.py` unchanged on the same
directory, writing to a temporary file, and compares the row it writes with the numbers above. It then shows the row
of the same family in the stored result of the paper, which differs because there the background is pooled over all
families and the random stream runs over all of them.
""")

code(r"""
# run the script of the repository on the test alignment (output to the temporary directory) and compare
out = TMP / 'counts_test.tsv'
r = subprocess.run([sys.executable, 'code/pipeline/05_counts/analyze.py', 'data/testaln', str(out)], cwd=ROOT, env=ENV, capture_output=True, text=True)
assert r.returncode == 0, scrub(r.stderr)
print(scrub(r.stdout).strip())
row = pd.read_csv(out, sep='\t').iloc[0]
cmp = pd.DataFrame({'analyze.py': [row.L, row.reps, row.KL_hot, row.KL_meso, row.KL_meso2, row.ogt_hot, row.ogt_meso],
                    'notebook': [Lc, len(acc), round(m[1], 4), round(m[2], 4), round(m[3], 4), round(m[4], 4), round(m[5], 4)]},
                   index=['L', 'reps', 'KL_hot', 'KL_meso', 'KL_meso2', 'ogt_hot', 'ogt_meso'])
cmp['equal'] = np.isclose(cmp['analyze.py'], cmp['notebook'], atol=5e-5); display(cmp)
assert cmp.equal.all()

# the same family in the stored run over all families (background pooled over families, other random stream)
st = pd.read_csv('results/counts/predicted/res_bac_hot60.tsv', sep='\t'); s = st[st.cog == 'COG0290'].iloc[0]
print('stored row, results/counts/predicted/res_bac_hot60.tsv: L %d, KL_hot %.4f, KL_meso %.4f, excess %+.2f bits' % (s.L, s.KL_hot, s.KL_meso, (s.KL_hot - s.KL_meso) * s.L))
print('families in the stored run: %d, median excess %.2f bits, median control %.2f bits'
      % (len(st), np.median((st.KL_hot - st.KL_meso) * st.L), np.median((st.KL_meso - st.KL_meso2) * st.L)))
""")

md(r"""
What was verified here: the restated functions give the same row as `analyze.py` to the four decimals that the script
writes, for this one family. What was not rerun: the stored tables of `results/counts`, which need the alignments of
all families (in the data archive, see section 6).
""")

# =====================================================================================================================
md(r"""
## 3. The figures of the main text

### Fig. 1. Why a domain of a thermophile should carry more information

*Main text: Results, "A higher stability requirement is paid for in information", Eqs. 2 to 4. Methods: "Stability
model". SI Appendix: section S5, "The stability model", with SI Tables S12 and S13 and SI Fig. S6 (shown in section 4
below).*

**What it shows.** Panel A plots stability against temperature for a domain of 140 residues of a mesophile that
grows at 35 °C and of a thermophile that grows at 65 °C, each melting 14 K above the growth temperature of its
organism. With the same entropy of unfolding the two curves differ by a constant $\Delta\Delta G$ (Eq. 4). Panel B
shows what this costs. At a common temperature the density of sequences falls with stability with slope $-\gamma$
(dashed line), and the wall below which the domain unfolds lies $\Delta\Delta G$ higher for the thermophile. The
excess information is the drop of the dashed line between the two walls, $\gamma\,\Delta\Delta G$ (Eq. 3).

**How to read it.** In A, the vertical distance between the curves is $\Delta\Delta G$. In B, the filled
distributions are the populations when mutations are rare, and the lines are the deterministic limit of Zeldovich
et al., with no sequences more than 20 kcal/mol above the mesophile wall.

**Script and inputs.** `code/figures/fig1_pnas.py`. The figure is computed from the model alone and reads no data
file.

The numbers that the caption and the text quote are $\Delta\Delta G=8.6$ kcal/mol and $\gamma\Delta\Delta G=8.5$ bits
with melting 14 K above growth, and 5.9 kcal/mol and 5.9 bits if the two domains are equally stable at the growth
temperatures (Results, last paragraph of the same section). The next cell evaluates Eq. 4 in closed form with the
entropy of the Methods and reproduces them.
""")

code(r"""
provenance('fig:model')

# Eq. 4 with Delta s(T) = 16.8 + 62 ln(T / 385 K) J/K/mol per residue (Methods, "Stability model"), L = 140 residues.
# The integral of ln(T/385) is T ln(T/385) - T, so no numerical integration is needed.
def ddG(T1, T2, L=140):
    F = lambda T: 16.8 * T + 62.0 * (T * np.log(T / 385.0) - T)     # antiderivative of Delta s, J/mol per residue
    return L * (F(T2) - F(T1)) / 4184.0                              # kcal/mol per domain
gamma = json.load(open('results/analysis/windows.json'))['gamma']   # 0.69 per kcal/mol, the value of the text (2h/sigma^2 with h = 1, sigma = 1.7)
print('2 h / sigma^2 = %.3f per kcal/mol; value used in the paper: %.2f per kcal/mol = %.3f bits per kcal/mol' % (2 / 1.7**2, gamma, gamma / np.log(2)))
K = 273.15
for name, off in (('melting 14 K above growth', 14.0), ('equal stability at the growth temperatures', 0.0)):
    g = ddG(35 + K + off, 65 + K + off)
    print('%-44s ddG = %.2f kcal/mol, gamma ddG = %.2f bits' % (name, g, gamma * g / np.log(2)))
""")

code(r"""
# draw Fig. 1 with the script of the repository (arguments as in run_all.sh), show what it prints, then the figure
print(run_fig('fig1_pnas.py', 'figures/fig1_pnas'))
show_png('fig1_pnas', 1100)
""")

md(r"""
### Fig. 2. Excess information and tree lengths in five windows of growth temperature

*Main text: Results, "Stationary information in windows of growth temperature" (panel A, Eqs. 5 and 6), "The excess
rises with growth temperature" (panel B) and "Thermophile trees are shorter" (panel C). SI Appendix: section S4,
"Windows of growth temperature", with SI Tables S6 to S11 and SI Figs. S4 and S5, and section S6 for the line of
panel C.*

**What it shows.** Panel A is one draw for one family (COG0290, the family of the worked examples of this notebook):
the GTDB tree pruned to the genomes drawn, one thermophile and one mesophile from each of 8 phyla, and the alignment
of the same sequences in the same order. Residues that differ from the most common residue of their class in the
column are colored, so that the more uniform columns of the thermophiles can be seen by eye. Panel B is the main
result: the excess stationary information of thermophile over mesophile domains (Eq. 6, free branch lengths) in the
five windows, against the mean growth temperature of the thermophiles drawn. Panel C is the length of the
thermophile tree of a family relative to its mesophile tree, per unit of RED, in the same fits.

**How to read it.** In B and C, filled points are all families of a window and open points are the families present
in every window. The grey point compares two samples of mesophiles and should lie at zero in B and at one in C. The
point at 26 °C compares mesophiles of 20 to 27 °C with mesophiles of 33 to 38 °C. The line of B is the prediction
$\gamma\,\Delta\Delta G$ of Fig. 1 for the mean length of the families of each window, and the band goes from equal
stability at the growth temperatures to melting 25 K above them.

**Script and inputs.** `code/figures/fig2_pnas.py` reads `results/analysis/windows.json` (written by
`code/analysis/windows.py` from the fits in `results/ratefit/out3`, which are the output of
`code/pipeline/07_ratefit/launch_win4.sh` on the cluster), `results/analysis/win4.json` for the comparison among
mesophiles, and for panel A `data/figdata/fig2_sample.tsv` with the alignment `data/testaln/COG0290.aln`.

The next cell prints, per window, the numbers that the text quotes in "The excess rises with growth temperature" and
"Thermophile trees are shorter".
""")

code(r"""
provenance('fig:obs')

# the windows: one entry per window of growth temperature, written by code/analysis/windows.py
W = json.load(open('results/analysis/windows.json'))
rows = []
for x in W['windows']:
    rows.append({'window (deg C)': x['w'].replace('_', ' to ').replace(' to 200', ' and above'), 'families': x['fam'],
                 'mean T thermophiles': round(x['Tt'], 1), 'mean T mesophiles': round(x['Tm'], 1), 'genomes per class': round(x['n'], 1),
                 'excess, free branch lengths (bits)': '%.1f (%.1f to %.1f)' % tuple(x['free']),
                 'excess, counts (bits)': '%.1f' % x['counts'][0],
                 'tree length ratio per RED': '%.2f (%.2f to %.2f)' % tuple(x['len_ratio_red'])})
display(pd.DataFrame(rows).style.hide(axis='index'))
print('families in at least one window: %d, in at least four: %d, in every window: %d' % (W['n_any'], W['n_four'], W['n_common']))
print('control, two samples of mesophiles: %.1f bits (%.1f to %.1f), %d families' % (*W['control']['free'], W['control']['fam']))

# the sample of panel A
S = pd.read_csv('data/figdata/fig2_sample.tsv', sep='\t')
print('\npanel A, data/figdata/fig2_sample.tsv: %d genomes, %d phyla' % (len(S), S.phylum.nunique())); display(S.head(4))
""")

code(r"""
print(run_fig('fig2_pnas.py', 'figures/fig2_pnas'))
show_png('fig2_pnas', 1400)
""")

md(r"""
The script prints the mean temperature of the thermophiles of each window, the excess, the tree length ratio per
unit of RED, and the comparison of cool with warm mesophiles together with the value of the model for it. These are
the numbers of the text: the excess rises from window to window, and the thermophile trees are shorter than the
mesophile trees in every window.

### Fig. 3. The excess and the rate of lineages

*Main text: Results, "The excess at equal lineage rate". SI Appendix: section S3, "Rate of evolution and stationary
information" (SI Tables S3 and S4), and section S6, "The rate of evolution of thermophiles".*

**What it shows.** Every row compares two classes of genomes on the same alignments, by the counts (Eq. 5, squares)
and by the fit with free branch lengths (Eq. 6, circles). The upper rows compare thermophiles of at least 60 °C with
mesophiles: drawn from the same phyla, drawn along the dated tree, and drawn from the same band of the rate of
marker proteins. The lower rows compare classes that do not differ in growth temperature: two samples of mesophiles,
slow against fast mesophiles, and large against small genomes.

**How to read it.** The question is how much of the excess comes with the slow evolution of thermophile lineages.
Among mesophiles the slow quarter of lineages carries more information than the fast quarter also by the fit with
free branch lengths, while large and small genomes do not differ. When thermophiles and mesophiles are drawn from the
same band of the marker rate, the excess is smaller than in the pooled design and stays above zero. The text
concludes from these rows that up to about half of the excess of the pooled class may come with the slow evolution
of thermophile lineages.

**Script and inputs.** `code/figures/fig3_pnas.py` reads the fits of the pooled design in
`results/ratefit/out2_deigo/` (one directory per design and draw, tables written by
`code/pipeline/07_ratefit/axis.py` with IQ-TREE 2.3.6 on the cluster). The next cell computes the first row from
these tables: the excess of each family is averaged over its draws, and the mean over families gets a bootstrap
interval over families.
""")

code(r"""
provenance('fig:rate')

# first row of Fig. 3: thermophiles of at least 60 deg C against mesophiles from the same phyla, three draws of genomes
d = pd.concat([pd.read_csv(f, sep='\t') for run in ('axisR_s7101', 'axisR_s8101', 'axisR_s9101')
               for f in sorted(glob.glob('results/ratefit/out2_deigo/%s/part_*.tsv' % run))], ignore_index=True)
print('rows (family x draw): %d' % len(d))
display(d[['cog', 'seed', 'n', 'nphyla', 'L', 'counts_t', 'counts_m', 'iqfree_len_t', 'iqfree_len_m', 'iqfree_D_t', 'iqfree_D_m']].head(4))
d['free'] = d.iqfree_D_t - d.iqfree_D_m          # excess with free branch lengths (Eq. 6), thermophiles minus mesophiles
d['cnt'] = d.counts_t - d.counts_m                # excess by the counts (Eq. 5)
f = d.groupby('cog')[['free', 'cnt']].mean()      # every family averaged over its draws
f = f[np.isfinite(f.free)]
print('families: %d' % len(f))
print('excess, free branch lengths: %.2f bits (%.2f to %.2f)' % mean_ci(f.free))
print('excess, counts:              %.2f bits (%.2f to %.2f)' % mean_ci(f.cnt))
""")

code(r"""
out = run_fig('fig3_pnas.py', 'results/ratefit/out2_deigo', 'figures/fig3_pnas'); print(out)
# the same text is stored in results/analysis: check that the rerun gives the same numbers
print('identical to results/analysis/fig3_pnas.txt:', out == open('results/analysis/fig3_pnas.txt').read())
show_png('fig3_pnas', 1100)
""")

md(r"""
The lines printed by the script are the numbers of the paragraph "The excess at equal lineage rate": the excess of
the pooled design, the same with genomes drawn along the dated tree, the two bands of rate, and the three controls.
""")

# =====================================================================================================================
md(r"""
## 4. The figures and generated tables of the SI Appendix

The SI Appendix has ten figures and fifteen tables. Nine of the tables are written by `code/analysis` into
`tables/` and are shown here as data frames, each in the section of the SI where it appears. The other six tables
were typed by hand from summaries of cluster runs. They are not regenerated by the repository, and we list at the end
of this section what `docs/provenance_map.tsv` records about each of them.

The tables are shown as they are stored. `run_all.sh` rewrites them from `results/` (it runs
`code/analysis/si_tables.py`, `si_checks.py` and `tab_rates.py` before the figures). The notebook does not rerun
these scripts, because it does not write to `results/` or `tables/`.

### SI section S2. Stationary information from the counts

#### SI Fig. S1. Counts: dependence of the excess on the number of lineages, on temperature and on the site

*Supports: main text, "Stationary information in windows of growth temperature" (the counts, Eq. 5) and Methods,
"Counts". SI Table S1 (hand-typed) lists the designs.*

**What it shows.** Four properties of the counts. (a) The median excess against the number of lineages sampled per
class, uncorrected and corrected for missed residues, with the control of mesophiles against mesophiles. (b) The
median excess against the difference in mean growth temperature of the two samples, for narrow bins of growth
temperature and for other sets of genomes (Bacteria and Archaea, measured or predicted temperatures). (c) The excess
per alignment column against the mean cost of a substitution at that position in a structure-conditioned language
model. (d) The excess per column against burial, with its two parts, the difference in column entropy and the
difference in the background term.

**How to read it.** Panel a shows that the excess of the counts depends on the number of lineages, which is one
reason why every comparison of the paper uses the same number of genomes in both classes. Panel b shows the rise of
the counts with the temperature difference. Panels c and d ask where in the protein the excess lies.

**Script and inputs.** `code/figures/figS_counts.py` reads the tables of `results/counts` (written on the cluster by
the scripts of `code/pipeline/05_counts`), for panel c `results/plm`, and for panel d
`results/analysis/burial_split.tsv`.
""")

code(r"""
provenance('fig:counts')

# panel a: the ladder of sample sizes (one row per family and number of lineages n)
lad = pd.read_csv('results/counts/ladder/res_ladder_nmax64.tsv', sep='\t'); display(lad.head(3))
print('families in the ladder: %d, numbers of lineages: %s' % (lad.cog.nunique(), sorted(int(v) for v in lad.n.unique())))

# panel b: thermophiles of narrow bins of growth temperature against mesophiles, n = 8; excess of a family = (KL_hot - KL_meso) * L
for b in ('50-55', '55-60', '60-65', '65-70', '70-80'):
    t = pd.read_csv('results/counts/temp_bins/res_cog_n8_%s_vs_20-40.01.tsv' % b, sep='\t')
    print('thermophiles of %s deg C: %3d families, median excess %.2f bits, temperature difference %.1f K'
          % (b, len(t), np.median((t.KL_hot - t.KL_meso) * t.L), (t.ogt_hot - t.ogt_meso).mean()))

# panel d: the excess per column by quintile of burial, with its entropy part and its background part
display(pd.read_csv('results/analysis/burial_split.tsv', sep='\t')[['quintile', 'cn', 'total', 'entropy', 'background', 'columns']].style.hide(axis='index'))
""")

code(r"""
out = run_fig('figS_counts.py', 'results/counts', 'figures/figS_counts'); print(out)
print('identical to results/analysis/figS_counts.txt:', out == open('results/analysis/figS_counts.txt').read())
show_png('figS_counts', 1300)
""")

md(r"""
#### SI Fig. S2. The excess from the counts, family by family

*Supports: Methods, "Counts" (the permutation control uses the same samples), and SI section S2.*

**What it shows.** One point per family: the excess of thermophiles of at least 60 °C over mesophiles from the
counts (purple) and the control of two samples of mesophiles (grey), for families with measured growth temperatures
and $n=8$ lineages per class from 8 phyla. Lines mark the medians.

**How to read it.** The figure shows the distribution behind a median. The caption quotes the median excess, the
share of families in which the excess is positive, and the median of the control, and the next cell computes the
three numbers from the table that the script reads. This is the same table format as in the worked example of
section 2.

**Script and inputs.** `code/figures/figS_strips.py` reads `results/counts/time_matched/res_meas_bac_hot60_n8.tsv`
(`code/pipeline/05_counts`).
""")

code(r"""
provenance('fig:strips')
t = pd.read_csv('results/counts/time_matched/res_meas_bac_hot60_n8.tsv', sep='\t'); display(t.head(3))
ex = (t.KL_hot - t.KL_meso) * t.L; ctl = (t.KL_meso - t.KL_meso2) * t.L       # as in figS_strips.py
print('families %d; median excess %.2f bits, positive in %.1f%% of families; median control %.2f bits' % (len(t), np.median(ex), 100 * (ex > 0).mean(), np.median(ctl)))
""")

code(r"""
print(run_fig('figS_strips.py', 'results/counts', 'figures/figS_strips'))
show_png('figS_strips', 700)
""")

md(r"""
### SI section S3. Rate of evolution and stationary information

#### SI Fig. S3. All estimators

*Supports: main text, "Stationary information in windows of growth temperature" (the simulations with a rate
difference of 30%) and "The excess at equal lineage rate". SI Tables S2, S3 and S4 (hand-typed) hold the numbers.*

**What it shows.** (A) Simulated alignments, one per family, in which the two classes differ in rate alone, in
profiles alone, or in both. Plotted is the fitted minus the realized difference in stationary information for three
estimators: the counts, one rate for both classes, and a rate per class. (B) The data, each design on one set of
alignments, with every estimator: counts, a rate per class on the dated tree or on RED (our model and IQ-TREE), the
branch lengths of the marker proteins, and free branch lengths, together with the control of two samples of
mesophiles.

**How to read it.** In A an estimator that separates rate from stationary information lies at zero when only the
rate differs. In B the estimators can be compared on the same alignments, from the one that ignores the tree (counts)
to the one that assumes no clock (free branch lengths).

**Script and inputs.** `code/figures/figS_rate.py` reads the simulation fits in `results/ratefit/out2_sims_fits`
(`code/pipeline/07_ratefit/rf2.py`) and the fits of the pooled design in `results/ratefit/out2_deigo` (`axis.py`).
The script expects the run directories of both in one directory, which `run_all.sh` and this notebook build from
symbolic links.
""")

code(r"""
provenance('fig:allest')

# panel A: one simulation run, rate difference of 30% alone, on RED. Columns true_* are the simulated values,
# real_D_* the stationary information realized in the simulated alignment, D_* and counts_* the estimates.
sim = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob('results/ratefit/out2_sims_fits/sim_LG_RED/part_*.tsv'))], ignore_index=True)
print('runs of simulations and fits: %s' % ', '.join(sorted(os.listdir('results/ratefit/out2_sims_fits'))))
print('sim_LG_RED: %d rows, simulation modes: %s' % (len(sim), dict(sim['mode'].value_counts())))
display(sim[['cog', 'mode', 'n', 'L', 'true_mu_t', 'true_mu_m', 'real_D_t', 'real_D_m', 'D_t', 'D_m', 'counts_t', 'counts_m']].head(4))
for mode, s in sim.groupby('mode'):
    real = s.real_D_t - s.real_D_m
    print('mode %-8s %3d families: fitted minus realized difference, rate per class %+.1f bits, counts %+.1f bits'
          % (mode, len(s), ((s.D_t - s.D_m) - real).mean(), ((s.counts_t - s.counts_m) - real).mean()))
""")

code(r"""
out = run_fig('figS_rate.py', LINKS, 'figures/figS_rate'); print(out if out.strip() else '(the script prints nothing)')
show_png('figS_rate', 1300)
""")

md(r"""
### SI section S4. Windows of growth temperature

This section of the SI holds the design of the main analysis and its checks. We follow its paragraphs.

#### SI Tables S6 and S7. Samples and excess in the windows

*Supports: main text, "The excess rises with growth temperature", and Fig. 2B.*

Table S6 lists the samples of the five windows (SI paragraph "Samples"). Table S7 gives the excess with free branch
lengths next to the prediction of the model (paragraph "The excess in the windows"). Both are written by
`code/analysis/si_tables.py` from `results/analysis/windows.json` and `windows_all.json`.
""")

code(r"""
provenance('tab:windows')
t_windows = show_table('tab_windows')
t_winexcess = show_table('tab_winexcess')
""")

md(r"""
#### SI Fig. S4. The windows of growth temperature with every estimator

*Supports: main text, "The excess rises with growth temperature" and "Thermophile trees are shorter". SI paragraph
"Every estimator". Table S8, shown after the figure, holds its numbers.*

**What it shows.** (A) The excess of thermophile domains in the five windows from the counts (squares), with a rate
per class on RED (diamonds) and with free branch lengths (filled circles, the estimate of the main text), against
the mean growth temperature of the thermophiles drawn, with the curve and band of Fig. 2B. (B) The rate per RED of
thermophiles relative to mesophiles from the marker proteins (triangles), the rate per class on RED (diamonds) and
the free tree length (filled circles), with the curve of Fig. 2C. Grey points are two samples of mesophiles.

**How to read it.** The three estimators of A order as expected if part of what the counts see is rate: the counts
are highest, and the two fits on trees lie below them. In B every measure of rate puts the thermophiles below one.

**Script and inputs.** `code/figures/figS_windows.py` reads `results/analysis/windows.json`, `windows_all.json` and
`si_control.json`.
""")

code(r"""
provenance('fig:windows')
# every estimator per window: [mean, lower, upper, families]; l_* are log ratios of rates (thermophiles over mesophiles)
WA = json.load(open('results/analysis/windows_all.json'))
display(pd.DataFrame({w: {k: '%.2f (%.2f to %.2f)' % tuple(v[:3]) for k, v in d.items() if k in ('counts', 'red', 'free')} for w, d in WA.items()}).T
        .rename(columns={'counts': 'counts (bits)', 'red': 'rate per class on RED (bits)', 'free': 'free branch lengths (bits)'}))
C = json.load(open('results/analysis/si_control.json'))
print('two samples of mesophiles: counts %.2f, rate per class on RED %.2f, free branch lengths %.2f bits' % (C['counts'][0], C['red'][0], C['free'][0]))
""")

code(r"""
print(run_fig('figS_windows.py', 'figures/figS_windows') or '(the script prints nothing)')
show_png('figS_windows', 1300)
""")

md(r"""
#### SI Table S8. Every estimator in the windows

*Supports: Fig. 2B and C and SI Fig. S4.* The excess by the three estimators and the rate of thermophiles relative
to mesophiles by the three measures of rate. Written by `code/analysis/si_tables.py`.
""")

code(r"""
t_winrates = show_table('tab_winrates')
""")

md(r"""
#### SI Table S9 and SI Fig. S5. Draws of genomes, genomes per class, phyla, and mesophiles of 35 against 26 °C

*Supports: main text, "The excess rises with growth temperature" (the comparison among mesophiles, the form of the
rise) and Methods, "Rate and stationary profiles". SI paragraphs "Draws of genomes and genomes per class", "Phyla"
and "Mesophiles of 35 against 26 °C".*

Table S9 gives the excess of each window for the single draws of genomes. Fig. S5 shows three checks.

**What the figure shows.** (A) The estimate of the main text (at most 32 genomes per class, eight draws, filled)
and the same with at most 14 genomes per class (four draws, open), with the means of the single draws as small
dots. (B) The intervals of the excess over families (thick bars) and over families and phyla (thin bars), and the
estimates of the jackknife without one phylum. (C) Mesophiles of 33 to 38 °C against mesophiles of 20 to 27 °C: the
excess of the warm class with free branch lengths and from the counts, against the ratio of the RED spanned by the
trees of the two classes, for three ways of drawing the classes (Table S11).

**How to read it.** A asks whether the result depends on which genomes were drawn and on how many. B asks how much
wider the intervals become when phyla, and not only families, are resampled. C is the test of the model inside the
mesophile range, where the difference in growth temperature is small and the predicted excess is small.

**Script and inputs.** `code/figures/figS_checks.py` reads `results/analysis/windows.json` and `win4.json`
(`code/analysis/win4.py`, from the fits in `results/ratefit/out3`). Tables S9 to S11 are written by
`code/analysis/si_checks.py`.
""")

code(r"""
provenance('tab:draws')
t_draws = show_table('tab_draws')

# the numbers behind panels A and C
W4 = json.load(open('results/analysis/win4.json'))
print('single draws, sd of the window means over the eight draws (bits): %s' % ', '.join('%.2f' % x['sd_draws'] for x in W['windows']))
for k in ('meso', 'mesobal', 'mesomatch'):
    print('mesophiles 33 to 38 against 20 to 27 deg C, classes drawn as "%s": %d families' % (k, W4['meso'][k]['fam']))
""")

code(r"""
print(run_fig('figS_checks.py', 'figures/figS_checks'))
show_png('figS_checks', 1400)
""")

md(r"""
#### SI Tables S10 and S11. Jackknife over phyla, and the comparison among mesophiles

Table S10 belongs to panel B of Fig. S5 and Table S11 to panel C. The text of the main paper quotes from Table S11
the excess of mesophiles of 35 °C over mesophiles of 26 °C for the balanced and matched classes, together with the
value of the model (Results, "The excess rises with growth temperature"). The script of Fig. 2 printed the same
comparison above with the opposite sign (cool relative to warm).
""")

code(r"""
t_jack = show_table('tab_jack')
t_meso = show_table('tab_meso')
""")

md(r"""
### SI section S5. The stability model

#### SI Table S12, SI Fig. S6 and SI Table S13

*Supports: main text, "A higher stability requirement is paid for in information" (Eqs. 2 to 4, Fig. 1) and Methods,
"Stability model".*

Table S12 evaluates the model with a hard wall and an upper limit of stability for the stability differences of the
five windows, for rare mutations and in the deterministic limit (the two populations of Fig. 1B). Table S13 gives the
stability difference $\Delta\Delta G$ of the five windows for five relations between melting and growth temperature.
Both are written by `code/analysis/si_tables.py`.

**What the figure shows.** Fig. S6 is the two-state form of the stability model. (a) The selection weight
$e^{2Nw(G)}$ of a sequence against its stability $G$, for a mesophile and for a thermophile, whose requirement is
shifted by $\Delta\Delta G$. (b) The density of sequences, which falls as $e^{-\gamma G}$, and the part of it that
selection keeps in each of the two.

**How to read it.** The figure is the smooth counterpart of the hard wall of Fig. 1B. The shift of the requirement
moves the population along $G$ without changing its shape, which is the content of Eq. 3.

**Script and inputs.** `code/figures/figS1.py` computes the model and reads no data. Its first argument is the stem
of a second figure that the paper does not use, and the notebook sends it to the temporary directory, as
`run_all.sh` does.
""")

code(r"""
provenance('fig:S1')
t_wall = show_table('tab_wall')
t_tmrel = show_table('tab_tmrel')
""")

code(r"""
print(run_fig('figS1.py', LINKS / 'prx_fig1', 'figures/figS1') or '(the script prints nothing)')
show_png('figS1', 1100)
""")

md(r"""
### SI section S6. The rate of evolution of thermophiles

#### SI Table S14 (rows of the windows)

*Supports: main text, "Thermophile trees are shorter" and "The excess at equal lineage rate" (the ratio of the
marker rates of the two classes).*

`code/analysis/tab_rates.py` writes the five rows of the windows of Table S14 into `tables/tab_rates_windows.tex`.
The file holds rows only, and the column names below are those of the table in the SI source. The first three rows
of the table in the SI (the main design and the dated-tree design) are typed by hand and are not in this file.
""")

code(r"""
provenance('tab:rates')
display(Markdown('**SI Table S14, rows of the windows** (`tables/tab_rates_windows.tex`). Ratio of thermophiles to mesophiles, geometric mean over families, 95% bootstrap interval.'))
t_rates = show_table('tab_rates_windows', columns=['sample', 'families', 'RED', 'markers', 'rate per class', 'free'])
""")

md(r"""
#### SI Fig. S7. Substitutions in thermophiles and mesophiles (SI section S6.1, "Substitution rates and dN/dS")

*Supports: main text, "The excess at equal lineage rate", and SI section S6.1.*

**What it shows.** (a) The share of alignment columns by the number of different residues among the eight
sequences of a sample. (b) The difference in $\log_2 d_N/d_S$ between thermophiles of at least 60 °C and other
genomes, from a regression on pairs of nearest genomes, without and with a fixed effect for each order. (c) The
excess information of thermophile over mesophile samples with no matching, and when both samples are drawn from
genomes with $d_N/d_S$ below, or above, 0.06.

**How to read it.** Panel a is a direct view of the counts. Panel b asks whether selection on proteins is stronger
in thermophiles as measured by $d_N/d_S$. Panel c asks whether the excess remains when the two classes have similar
$d_N/d_S$.

**Script and inputs.** `code/figures/figS4.py`. The numbers of this figure are typed into the script. They were
copied from the summaries of the codeml runs on the cluster (`code/pipeline/09_dnds`), which are stored in
`results/dnds/summary_robust.txt`, `summary_clean.txt` and `summary_all_gtdb.txt`. The next cell shows the head of
each summary, so that the typed numbers can be compared with their source.
""")

code(r"""
provenance('fig:dnds')
for f in ('summary_robust.txt', 'summary_clean.txt', 'summary_all_gtdb.txt'):
    lines = open('results/dnds/' + f).read().splitlines()
    print('---- results/dnds/%s (%d lines), first lines:' % (f, len(lines)))
    for l in lines[:6]: print('   ', l[:170])
""")

code(r"""
print(run_fig('figS4.py', 'figures/figS4') or '(the script prints nothing)')
show_png('figS4', 1300)
""")

md(r"""
### SI section S7. Sites: language models, the tilt of accepted substitutions and burial

#### SI Fig. S8. Steepening of selection measured on accepted substitutions (SI section S7.2)

*Supports: main text, "Sites", and Methods, "Language models and tilt".*

**What it shows.** If all sites contribute additively to stability, a higher requirement steepens selection at
every site by a fraction $\varepsilon$. The figure measures this on the substitutions that were accepted: the tilt
of accepted substitutions toward favorable scores of a structure-conditioned language model (ProSST), in
thermophiles relative to mesophiles, $\kappa_t/\kappa_m-1$. Points are pairs of sequences binned by identity. The
line and band are the estimate over all pairs matched on family and identity, and the dashed line is the estimate
with all pairs of a family pooled. The grey band is what the estimator returns for selection steeper by 3 to 7% in
simulations with exact site scores.

**How to read it.** The pooled estimate and the matched estimate differ several fold. The text ("Sites") gives both
and discusses the two explanations.

**Script and inputs.** `code/figures/figS_tilt.py` reads `results/analysis/tilt_ml.npz` and `tilt_calib.npz`,
written by `code/analysis/tilt_ml.py` and `tilt_calib.py` from the accepted substitutions in `results/plm`
(`code/pipeline/08_plm_structure`, language model scores computed on GPUs).
""")

code(r"""
provenance('fig:tilt')
# the estimates as written by code/analysis/tilt_ml.py: first lines of its text output, and the bins of the figure
for l in open('results/analysis/tilt_ml.txt').read().splitlines()[:2]: print(l)
z = np.load('results/analysis/tilt_ml.npz')
display(pd.DataFrame(z['bins'], columns=['identity from', 'identity to', 'families', 'steepening', 'lower', 'upper']).style.hide(axis='index').format(precision=4))
print('matched on family and identity: %+.4f (%+.4f to %+.4f)' % tuple(z['matched']))
print('all pairs of a family pooled:   %+.4f (%+.4f to %+.4f)' % tuple(z['unmatched']))
""")

code(r"""
print(run_fig('figS_tilt.py', 'figures/figS_tilt') or '(the script prints nothing)')
show_png('figS_tilt', 800)
""")

md(r"""
#### Burial and the site relation (SI section S7.2): an open point

SI section S7.2 also evaluates the site relation of the main text ("Sites") on buried and exposed columns. The
script `code/analysis/burial_eq5.py` computes the steepening $\varepsilon$ that puts the measured excess into the
site relation with the fitted profiles. Its stored output is shown below. It gives 59,011 columns and
$\varepsilon=0.0302$, where the SI text has 58,960 columns (section S7.2, paragraph on the rate per class on RED)
and $\varepsilon=0.031$ (0.020 to 0.042) (`si_new/s7_site.tex`). The number of families (442) agrees. The difference
is small, and its origin was not found: the script of the repository and the text do not give the same count of
columns. We state it here as an open point.
""")

code(r"""
print(open('results/analysis/burial_eq5.txt').read())
""")

md(r"""
### SI section S8. Other properties of genomes and the remaining variance

#### SI Fig. S9. Counts: information per domain among mesophiles

*Supports: SI section S8. The main text compares large and small genomes with the fit with free branch lengths
(Fig. 3).*

**What it shows.** Among mesophiles (20 to 40 °C, predicted temperatures, $n=8$): (a) the median difference in
information of each eighth of genome size against samples of all mesophiles, and (b) the median difference between
two classes of mesophile genomes, the first named against the second, for a series of genome properties.

**How to read it.** The figure is the background against which the excess of thermophiles has to be seen: how much
the counts differ between classes of genomes that do not differ in growth temperature.

**Script and inputs.** `code/figures/figS2.py` reads the count tables in `results/counts/covariates` and
`results/counts/lifestyle` (`code/pipeline/05_counts` on the classes of genomes defined by
`code/pipeline/06_covariates`).
""")

code(r"""
provenance('fig:meso')
# panel a: eighths of genome size against all mesophiles. Median over families of (KL_hot - KL_meso) * L,
# where "hot" is here the first class of the contrast (the eighth) and "meso" the second (all mesophiles).
for k in range(8):
    t = pd.read_csv('results/counts/covariates/res_oct_genome_size_%d.tsv' % k, sep='\t')
    print('eighth %d of genome size: %3d families, median difference %+.2f bits' % (k + 1, len(t), np.median((t.KL_hot - t.KL_meso) * t.L)))
""")

code(r"""
out = run_fig('figS2.py', 'results/counts', 'figures/figS2'); print(out)
print('identical to results/analysis/figS2.txt:', out == open('results/analysis/figS2.txt').read())
show_png('figS2', 1300)
""")

md(r"""
#### SI Fig. S10. Counts: temperature crossed with other properties of genomes

*Supports: SI section S8.*

**What it shows.** (a) The median excess of thermophiles of at least 60 °C over mesophiles when both samples are
drawn from the same class of genomes (a range of genome size, a range of the number of KEGG orthologs, free living,
aerobes, anaerobes). (b) The median difference of large against small genomes inside three ranges of growth
temperature. (c) The share of the variance of the mean information per domain over random samples of genomes that
each block of covariates accounts for.

**How to read it.** If the excess of thermophiles came from another property that thermophiles share, it would
shrink when both samples are drawn from genomes with that property. Panel a shows the excess inside each class next
to the excess over all genomes (black symbol and dashed line).

**Script and inputs.** `code/figures/figS3.py` reads `results/counts/cross` (`code/pipeline/05_counts`). The
numbers of panel c are typed into the script from `results/dnds/summary_regression4.txt` (the regression of
`code/pipeline/09_dnds`).
""")

code(r"""
provenance('fig:cross')
t = pd.read_csv('results/counts/cross/res_tm_all.tsv', sep='\t'); display(t.head(3))
print('all genomes: %d families, median excess %+.1f bits' % (len(t), np.median((t.KL_hot - t.KL_meso) * t.L)))
print('---- results/dnds/summary_regression4.txt, first lines:')
for l in open('results/dnds/summary_regression4.txt').read().splitlines()[:8]: print('   ', l[:170])
""")

code(r"""
out = run_fig('figS3.py', 'results/counts', 'figures/figS3'); print(out)
print('identical to results/analysis/figS3.txt:', out == open('results/analysis/figS3.txt').read())
show_png('figS3', 1300)
""")

md(r"""
### The hand-typed tables of the SI

Six SI tables are not written by code: S1 (`tab:designs`), S2 (`tab:sim`), S3 (`tab:rate`), S4 (`tab:axis`), S5
(`tab:hb`) and S15 (`tab:ratesim`), and the first rows of S14. They were typed from the output of summary scripts
that ran on the cluster. `docs/provenance_map.tsv` records for each the summary script, the cluster step, and what
was checked against the files of the repository when it was assembled. The next cell prints these rows in full.
According to them, Table S5 was found only in the project log and was not reproduced, and Table S15 was not traced.
""")

code(r"""
hand = PROV[PROV.paper_item.str.contains('hand-typed')]
for _, r in hand.iterrows():
    print('SI Table %s (%s)\n   script:  %s\n   status:  %s\n' % (SI_TAB.get(r.label, '?'), r.label, r.script, r.produced_on))
""")

# =====================================================================================================================
md(r"""
## 5. Worked example: one fit with free branch lengths

*Main text: Results, "Stationary information in windows of growth temperature" (Eq. 6), and Methods, "Rate and
stationary profiles". SI Appendix: sections S3 and S4.*

Every point of Fig. 2B is a mean over several hundred families, and every family is a mean over eight draws of
genomes. One unit of this computation is the fit of one family in one draw: a sample of thermophiles and a sample of
mesophiles of the same size are drawn, the GTDB tree is pruned to each sample, and a substitution model with the 64
profiles as a frequency mixture is fitted to each class on its own, with the topology fixed and every branch length
free. The tree length of a class is the sum of its fitted branch lengths, and its stationary information is Eq. 6
with the fitted weights of the profiles.

On the cluster this is done by `code/pipeline/07_ratefit/axis.py`, which calls IQ-TREE. We repeat it here for the
family COG0290 and the first of the eight draws of the hottest window (70 °C or above, seed 71001, up to four orders
per phylum), and compare with the row that the cluster run stored in `results/ratefit/out3/cat/`.

`axis.py` is a command-line script that parses its arguments when it is loaded, so it cannot be imported. The
notebook imports the two modules that do its work, `rf2.py` (drawing of the samples, the model, our own fit) and
`tree.py` (pruning of the tree), and repeats the few lines of `axis.py` that connect them, with the same arguments.

**An open point.** The trees fitted by IQ-TREE were not kept. The repository stores, per family, class and draw, the
tree length, the gamma shape, the likelihood and the stationary information, and the list of genomes drawn
(`results/ratefit/out3/draws/`). The single branch lengths can therefore only be obtained by rerunning the fit, as we
do here for one case.

### The stored row and the stored draw
""")

code(r"""
COG, SEED = 'COG0290', 71001
# the stored result of the cluster run for this family and draw (written by axis.py with IQ-TREE 3.0.1, see docs/SOFTWARE.md)
cat = pd.read_csv('results/ratefit/out3/cat/hot_o4_v3_s%d.tsv' % SEED, sep='\t')
ST = cat[cat.cog == COG].iloc[0]
print('families fitted in this draw of the window: %d' % len(cat))
display(ST[['cog', 'seed', 'n', 'nphyla', 'L', 'counts_t', 'counts_m', 'tred_t', 'tred_m', 'red_mu_t', 'red_mu_m', 'red_alpha', 'red_ll', 'red_D_t', 'red_D_m',
            'iqfree_len_t', 'iqfree_len_m', 'iqfree_alpha_t', 'iqfree_alpha_m', 'iqfree_D_t', 'iqfree_D_m', 'iqfree_ll_t', 'iqfree_ll_m']].to_frame('stored').T)

# the genomes that the cluster run drew for this family: thermophiles (t) and mesophiles (m)
DRAW = {'t': [], 'm': []}
for l in open('results/ratefit/out3/draws/hot_o4_s%d.tsv' % SEED):
    c, k, acc = l.split()
    if c == COG: DRAW[k].append(acc)
print('stored draw: %d thermophiles, %d mesophiles' % (len(DRAW['t']), len(DRAW['m'])))
""")

md(r"""
### Step 1. Draw the genomes again and prune the tree

`rf2.prepare` reads the alignment, keeps the columns with a gap fraction below 0.2, and draws the two classes: from
every phylum that contains both, up to four orders, and up to two genera per order and class, with the same number
of genomes in both classes. The random generator is seeded with the seed of the draw and a checksum of the name of
the family, exactly as in `axis.py`, so the draw can be replayed. `tree.prune` cuts the reference tree of GTDB
(`data/red_tree.npz`, with branch lengths in RED and in substitutions of the marker proteins) down to the genomes of
one class.
""")

code(r"""
# the modules of the pipeline, imported from where they are (no copy)
sys.path.insert(0, os.path.join('code', 'pipeline', '07_ratefit'))
import rf2
from tree import prune, newick

# reference tree of GTDB: parent array, branch lengths in RED (blen_red) and in substitutions per site (blen), names of the tips
tz = dict(np.load('data/red_tree.npz', allow_pickle=True)); tz['names'] = tz['names'].astype(object)
print('reference tree arrays:', {k: v.shape for k, v in tz.items()})

# the arguments of the run of the hottest window (code/pipeline/07_ratefit/launch_win4.sh: --seed 71001 --orders_per 4 --tlo 70 --thi 200)
ARGS = argparse.Namespace(time='RED', design='RED', classes='tm', rr=None, exclude='', orders_per=4, tlo=70.0, thi=200.0, mlo=20.0, mhi=40.0,
                          nmax=32, nmin=10, balance=False, match=0)
P = np.load('data/bank64.npy')                                    # the bank: 64 amino acid profiles (rows) over 20 amino acids
print('bank of profiles:', P.shape, ' rows sum to one:', bool(np.allclose(P.sum(1), 1)))

def counts_D(Bm, ph):
    # the counts of Eq. 5 for one sample, as the function of the same name in axis.py
    s = 0.0
    for j in range(Bm.shape[1]):
        x = Bm[:, j][Bm[:, j] < 20]; q = np.bincount(x, minlength=20) / max(len(x), 1); nz = q > 0; s += (q[nz] * np.log2(q[nz] / ph[nz])).sum()
    return s

def draw_family(aln_file):
    # the lines of axis.py from the seeding of the generator to the pruned trees, for one family
    rng = np.random.default_rng([SEED, zlib.crc32(COG.encode())])
    cls, A_, n, nph = rf2.prepare(aln_file, tz, rng, ARGS, None)      # cls[c] = (tree, {genome: sequence}, RED of the tree, length in substitutions)
    L = A_.shape[1]
    phi = [np.bincount(A_[c * n:(c + 1) * n][A_[c * n:(c + 1) * n] < 20], minlength=20) + 1.0 for c in range(2)]; phi = [x / x.sum() for x in phi]
    kl = [(P * np.log2(P / phi[c][None, :])).sum(1) for c in range(2)]                # D_KL(P_k || phi_c) of every profile, in bits
    trees = [prune(tz['parent'], tz['blen_red'], tz['names'], set(cls[c][1])) for c in range(2)]   # (parent, branch lengths, names) per class
    cnt = [counts_D(A_[c * n:(c + 1) * n], phi[c]) for c in range(2)]
    return dict(cls=cls, A=A_, n=n, nph=nph, L=L, phi=phi, kl=kl, trees=trees, counts=cnt)

t0 = time.time(); F = draw_family('data/testaln/%s.aln' % COG)
print('drawn in %.1f s: %d genomes per class from %d phyla, %d columns' % (time.time() - t0, F['n'], F['nph'], F['L']))
for c, k in enumerate('tm'):
    X = F['cls'][c][1]
    print('class %s: same genomes in the same order as the stored draw: %s; RED of the pruned tree %.4f (stored %.4f)'
          % (k, list(X) == DRAW[k], F['cls'][c][2], ST['tred_' + k]))
print('counts (Eq. 5): thermophiles %.3f, mesophiles %.3f bits (stored %.3f, %.3f)' % (F['counts'][0], F['counts'][1], ST.counts_t, ST.counts_m))

# who was drawn: temperature and phylum of the genomes, from the headers of the alignment
hdr = {h[0]: h for h in H}
display(pd.DataFrame([dict(cls='thermophile' if c == 0 else 'mesophile', genome=g, T=float(hdr[g][1]), phylum=hdr[g][3], order=hdr[g][4])
                      for c in range(2) for g in F['cls'][c][1]]).groupby(['cls', 'phylum']).agg(genomes=('genome', 'size'), mean_T=('T', 'mean')).round(1))
""")

md(r"""
### Step 2. Our own fit with one rate per class on RED

Before the fit with free branch lengths, `axis.py` fits the model of `rf2.py`: the pruned trees keep their branch
lengths in RED, and each class has one rate $\mu_c$ that scales them, a shared gamma shape, and its own weights of
the 64 profiles. This is the estimator "rate per class on RED" of SI Fig. S4 and Table S8. It runs in pure numpy and
needs no external program, so it can be compared with the stored row on any machine.
""")

code(r"""
t0 = time.time()
M = rf2.Model(P, 'LG', rf2.load_lg('data/lg.dat'))                 # LG exchangeabilities with the 64 profiles as stationary frequencies
m1 = rf2.fit_family([(rf2.Tree(*F['trees'][c]), F['cls'][c][1]) for c in range(2)], M)
D_red = [F['L'] * (m1['w'][c] * F['kl'][c]).sum() for c in range(2)]          # Eq. 6 with the fitted weights
print('fitted in %.0f s' % (time.time() - t0))
cmp = pd.DataFrame({'rerun': [m1['mu'][0], m1['mu'][1], m1['alpha'], m1['ll'], D_red[0], D_red[1], D_red[0] - D_red[1]],
                    'stored': [ST.red_mu_t, ST.red_mu_m, ST.red_alpha, ST.red_ll, ST.red_D_t, ST.red_D_m, ST.red_D_t - ST.red_D_m]},
                   index=['rate, thermophiles', 'rate, mesophiles', 'gamma shape', 'log likelihood', 'D thermophiles (bits)', 'D mesophiles (bits)', 'excess (bits)'])
cmp['difference'] = cmp.rerun - cmp.stored; display(cmp.style.format('{:.4f}'))
""")

md(r"""
### Step 3. Free branch lengths with IQ-TREE

For each class `axis.py` writes the sub-alignment of the genomes drawn and the pruned tree, and runs

`iqtree -s <alignment> -te <tree> -m LG+BANK+G4 -mdef data/bank64.nex --prefix <prefix> -T 2 -redo -quiet`

The option `-te` fixes the topology and lets IQ-TREE optimize every branch length. `LG+BANK+G4` is defined in
`data/bank64.nex`: the LG exchangeabilities with the 64 profiles as a frequency mixture whose weights are estimated,
and four gamma categories. The tree length and the likelihood are read from the report, and the weights and the
gamma shape from the checkpoint file, where they are written with full precision. The cell below does the same. It
needs an IQ-TREE binary (`iqtree3` or `iqtree2`). If none is found the cell says so and the notebook continues.
""")

code(r"""
def find_binary(names):
    # a program on the PATH, or in the usual directory of Homebrew on macOS
    for nm in names:
        p = shutil.which(nm) or (os.path.join('/opt/homebrew/bin', nm) if os.path.exists(os.path.join('/opt/homebrew/bin', nm)) else None)
        if p: return p
    return None
IQTREE = find_binary(['iqtree3', 'iqtree2']); MAFFT = find_binary(['mafft'])

def iqtree_free(Fd, tag):
    # write alignment and tree of each class and fit with free branch lengths, as axis.py (function iqtree and the loop over classes)
    res = []
    for c, k in enumerate('tm'):
        pre = str(TMP / ('%s_%s_%s' % (COG, tag, k)))
        with open(pre + '_aln.fa', 'w') as g:
            for name, x in Fd['cls'][c][1].items(): g.write('>%s\n%s\n' % (name, ''.join(rf2.AA[j] if j < 20 else '-' for j in x)))
        open(pre + '_red.nwk', 'w').write(newick(*Fd['trees'][c]))
        cmd = [IQTREE, '-s', pre + '_aln.fa', '-te', pre + '_red.nwk', '-m', 'LG+BANK+G4', '-mdef', 'data/bank64.nex', '--prefix', pre + '_F', '-T', '2', '-redo', '-quiet']
        t0 = time.time(); subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        rep = open(pre + '_F.iqtree').read()
        ll = float(re.search(r'Log-likelihood of the tree:\s*(-?[0-9.]+)', rep).group(1))
        tl = float(re.search(r'Total tree length \(sum of branch lengths\):\s*([0-9.eE+-]+)', rep).group(1))
        ck = gzip.open(pre + '_F.ckp.gz', 'rt').read()
        w = np.array([float(x) for x in re.search(r'prop:\s*([^\n]+)', ck).group(1).split(',')]); w = w / w.sum()
        alpha = float(re.search(r'gamma_shape:\s*([0-9.eE+-]+)', ck).group(1))
        res.append(dict(len=tl, alpha=alpha, D=Fd['L'] * (w * Fd['kl'][c]).sum(), ll=ll, w=w, sec=time.time() - t0, treefile=pre + '_F.treefile'))
    return res

def compare_iq(res):
    rows = {}
    for c, k in enumerate('tm'):
        nm = 'thermophiles' if k == 't' else 'mesophiles'
        for q, lab in (('len', 'tree length'), ('alpha', 'gamma shape'), ('D', 'D (bits)'), ('ll', 'log likelihood')):
            rows['%s, %s' % (lab, nm)] = (res[c][q], ST['iqfree_%s_%s' % (q, k)])
    rows['excess D_t - D_m (bits)'] = (res[0]['D'] - res[1]['D'], ST.iqfree_D_t - ST.iqfree_D_m)
    rows['tree length ratio t / m'] = (res[0]['len'] / res[1]['len'], ST.iqfree_len_t / ST.iqfree_len_m)
    d = pd.DataFrame(rows, index=['rerun', 'stored']).T; d['difference'] = d.rerun - d.stored; return d

IQ = None
if IQTREE is None:
    print('IQ-TREE was not found (iqtree3 or iqtree2 on the PATH). This step is skipped. The stored values are in the row shown above.')
else:
    v = subprocess.run([IQTREE, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    print('binary: %s; %s' % (os.path.basename(IQTREE), v))
    IQ = iqtree_free(F, 'stored')
    print('run time: %.0f s (thermophiles), %.0f s (mesophiles)' % (IQ[0]['sec'], IQ[1]['sec']))
    display(compare_iq(IQ).style.format('{:.4f}'))
""")

md(r"""
The table compares the rerun on this machine with the row stored by the cluster run. Stored tree lengths have four
decimals and stored values of $\mathcal{D}$ and of the likelihood three. The rerun uses the same version of IQ-TREE
on another platform. SI section S4, paragraph "Orders per phylum, version of IQ-TREE and machine", compares fits of
the same samples on the cluster and on a Mac for all windows, and the next cell prints what
`results/analysis/win4.json` holds for the hottest window.

For this family and this draw the excess is negative: the thermophile sample has the lower stationary information.
Single families in single draws scatter widely around the mean of the window, as the stored table of the whole draw
shows in the next cell. The fitted profile weights and the fitted tree of the rerun follow.
""")

code(r"""
# spread of the excess over the families of this one draw of the hottest window, and where COG0290 lies
ex = cat.iqfree_D_t - cat.iqfree_D_m
print('this draw of the window: %d families, mean excess %.1f bits, standard deviation over families %.1f bits; COG0290: %.1f bits'
      % (ex.notna().sum(), ex.mean(), ex.std(), ST.iqfree_D_t - ST.iqfree_D_m))
# cluster against Mac for the same samples of the hottest window (code/analysis/win4.py)
print('same samples fitted on the cluster and on a Mac, hottest window:', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in W4['mac_deigo']['70_200']['platform'].items()})

if IQ is not None:
    # the weights of the 64 profiles in the two classes, and the divergence of each profile from the composition of the class
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.2))
    o = np.argsort(F['kl'][1])
    ax[0].plot(F['kl'][1][o], IQ[0]['w'][o], 'o', ms=3, color='tab:orange', label='thermophiles'); ax[0].plot(F['kl'][1][o], IQ[1]['w'][o], 'o', ms=3, color='tab:blue', label='mesophiles')
    ax[0].set_xlabel('D_KL of the profile from the composition (bits)'); ax[0].set_ylabel('fitted weight of the profile'); ax[0].legend(frameon=False, fontsize=8)
    ax[0].set_title('notebook only: fitted weights of the 64 profiles', fontsize=9)
    # branch lengths of the fitted trees (the trees that the repository does not store)
    from Bio import Phylo
    for c, (k, col) in enumerate((('thermophiles', 'tab:orange'), ('mesophiles', 'tab:blue'))):
        tr = Phylo.read(IQ[c]['treefile'], 'newick'); bl = sorted(cl_.branch_length for cl_ in tr.find_clades() if cl_.branch_length is not None)
        ax[1].plot(bl, np.arange(1, len(bl) + 1) / len(bl), color=col, label='%s: %d branches, sum %.2f' % (k, len(bl), sum(bl)))
    ax[1].set_xscale('symlog', linthresh=0.01); ax[1].set_xlabel('fitted branch length (substitutions per site)'); ax[1].set_ylabel('cumulative share of branches')
    ax[1].legend(frameon=False, fontsize=8); ax[1].set_title('notebook only: branch lengths of the two fitted trees', fontsize=9)
    fig.tight_layout(); plt.show()
""")

md(r"""
### Step 4. From sequences to the alignment with MAFFT

The alignments of the paper were made with MAFFT 7.526, `mafft --auto --thread 8 --quiet`
(`code/pipeline/04_alignment/align.sbatch`). The repository ships the unaligned sequences of the example family in
`data/example_aln/COG0290.fa`. The next cell aligns them again and compares the result with the stored alignment
`data/testaln/COG0290.aln`. If MAFFT is not installed, the cell says so and the rest is skipped.

Two alignments of the same sequences can differ in the number of columns and still align the same residues. We
therefore compare them by the pairs of residues that they place in the same column, for random pairs of sequences.
""")

code(r"""
def read_fasta(fn):
    Hh, S = [], []
    for l in open(fn):
        if l[0] == '>': Hh.append(l[1:].strip()); S.append([])
        else: S[-1].append(l.strip())
    return Hh, [''.join(s) for s in S]

def aligned_pairs(a, b):
    # set of (position in sequence a, position in sequence b) of the residues that share a column
    ra = rb = 0; out = set()
    for x, y in zip(a, b):
        if x != '-' and y != '-': out.add((ra, rb))
        ra += x != '-'; rb += y != '-'
    return out

REALN = None
if MAFFT is None:
    print('MAFFT was not found on the PATH. This step is skipped.')
else:
    v = subprocess.run([MAFFT, '--version'], capture_output=True, text=True); print('binary: mafft; version %s' % (v.stderr or v.stdout).strip())
    REALN = str(TMP / ('%s.aln' % COG)); t0 = time.time()
    with open(REALN, 'w') as g: subprocess.run([MAFFT, '--auto', '--thread', '8', '--quiet', 'data/example_aln/%s.fa' % COG], stdout=g, check=True)
    print('aligned in %.0f s' % (time.time() - t0))
    h1, s1 = read_fasta('data/testaln/%s.aln' % COG); h2, s2 = read_fasta(REALN)
    print('sequences: stored %d, rerun %d; same headers in the same order: %s' % (len(h1), len(h2), h1 == h2))
    print('same residues in every sequence: %s' % all(a.replace('-', '').upper() == b.replace('-', '').upper() for a, b in zip(s1, s2)))
    print('columns: stored %d, rerun %d; rows that are identical as strings: %d of %d' % (len(s1[0]), len(s2[0]), sum(a == b for a, b in zip(s1, s2)), len(s1)))
    r = np.random.default_rng(0); tot = same = tot2 = 0
    for _ in range(2000):
        i, j = r.choice(len(s1), 2, replace=False)
        p1, p2 = aligned_pairs(s1[i], s1[j]), aligned_pairs(s2[i], s2[j]); tot += len(p1); same += len(p1 & p2); tot2 += len(p2)
    print('aligned residue pairs of 2000 random pairs of sequences: %d in the stored alignment, of which %d (%.4f%%) are also aligned in the rerun; the rerun has %d'
          % (tot, same, 100 * same / tot, tot2))
""")

md(r"""
The rerun does not reproduce the stored file byte for byte. The sequences and their order are the same, the number
of columns differs by a few, and nearly all aligned pairs of residues agree (numbers above). The stored alignment
was made on the cluster and the rerun on another machine with the same version of MAFFT. We did not establish which
difference between the two installations causes it.

What matters for the paper is whether such a difference moves the estimate. The last cell of this section replays
the same draw on the realigned sequences and fits it again.
""")

code(r"""
if REALN is not None:
    F2 = draw_family(REALN)
    print('realigned: %d genomes per class from %d phyla, %d columns (stored alignment: %d, %d, %d)' % (F2['n'], F2['nph'], F2['L'], F['n'], F['nph'], F['L']))
    print('same genomes drawn: %s' % all(list(F2['cls'][c][1]) == list(F['cls'][c][1]) for c in range(2)))
    print('counts: thermophiles %.3f, mesophiles %.3f bits (stored alignment %.3f, %.3f)' % (F2['counts'][0], F2['counts'][1], F['counts'][0], F['counts'][1]))
    if IQTREE is not None:
        IQ2 = iqtree_free(F2, 'realigned'); print('IQ-TREE on the realigned sample, compared with the row stored by the cluster run:')
        display(compare_iq(IQ2).style.format('{:.4f}'))
else:
    print('skipped (MAFFT not found)')
""")

md(r"""
The comparison is reported as it comes out, with no setting adjusted to improve it. What this section verified: the
draw of genomes of the cluster run is replayed exactly from the seed, our own fit on RED reproduces the stored row
to its printed precision, and the fit with free branch lengths and the realignment reproduce the stored values to
the extent shown in the tables above. It verified one family in one draw. The other fits of the paper (several
hundred families, five windows and eight draws, and the checks) were not rerun here. They need the alignments of the
data archive and the cluster launchers of `code/pipeline/07_ratefit`.
""")

# =====================================================================================================================
md(r"""
## 6. From raw data

Everything above starts from tables in `data/` and `results/`. This section describes how they were made. The steps
ran on two SLURM clusters, a CPU cluster (called Deigo in the READMEs) and a GPU cluster (Saion), and cannot be
rerun inside a notebook. Each step has a directory in `code/pipeline/` with the scripts and launchers as they were
run and a README that lists what each script reads and writes. `code/pipeline/config.sh` holds the paths of the
cluster, `DATA.md` the sources of the data, and `docs/SOFTWARE.md` the versions, which the next cell prints together
with the list of files of every step. The statements below are taken from these files.
""")

code(r"""
# software and versions as recorded in docs/SOFTWARE.md
display(Markdown(open('docs/SOFTWARE.md').read()))
# the steps of the pipeline and their files
for d in sorted(glob.glob('code/pipeline/*/')):
    fs = sorted(f for f in os.listdir(d) if f != 'README.md' and not f.startswith('.'))
    print('%-34s %3d files: %s%s' % (d, len(fs), ', '.join(fs[:6]), ', ...' if len(fs) > 6 else ''))
""")

md(r"""
**01_genomes: genome sets and their proteins.** The starting point is a local database of the proteins of GTDB
release 232 with their eggNOG annotation, queried with DuckDB 1.5.4. `pick_genomes.py` selects the genomes of a set,
one genome per genus and bin of predicted temperature, among genomes that meet the limits on completeness and
contamination, and `extract.sbatch` and `pred_pipeline.sbatch` extract their proteins (for archaea `pick_arc.py`
and `arc2.sbatch`). Input: the proteome database and the genome table. Output: the list of genomes of each set and
the proteins of these genomes by root-level group. See `code/pipeline/01_genomes/README.md`.

**02_ogt: growth temperatures from gene content.** The optimal growth temperature of every genome is predicted from
the number of proteins it has in each of the root-level COGs listed in `data/cogs_all.txt`, following Koldaeva et
al., with gradient-boosted trees (xgboost 3.1.1) trained on the genomes with measured temperatures in ten splits by
phylum. For the held-out error every genome is predicted by the models of the splits in which it was not used for
training. `train_ogt_model.py`
trains, `predict_ogt.py` and `predict.sbatch` predict for all genomes, and `build_master_table.py` assembles
`data/genomes/master_genomes.tsv.gz`. The held-out errors quoted in the paper are reported in
`code/pipeline/02_ogt/README.md`. The fitted model is in the data archive.

**03_families: single-copy families of about one domain.** `select_fams.py` keeps the root-level groups of 70 to
250 residues that are single copy in the genomes of a set and writes one FASTA file per family with the header `genome|temperature|class|phylum|order|genus`. `protein_ids.sbatch` traces
every sequence back to its GTDB protein identifier and writes `family_members_<set>.tsv.gz` (data archive). Output
in the repository: `data/families/families_<set>.tsv`. See `code/pipeline/03_families/README.md`.

**04_alignment: one alignment per family.** `align.sbatch` runs MAFFT 7.526, `mafft --auto --thread 8 --quiet`, on
every family. Input: the FASTA files of step 03. Output: one alignment per family (data archive). Section 5 of this
notebook reran this step for one family.

**05_counts: information per domain from amino acid counts.** The scripts `analyze*.py` draw $n$ genomes per class
from the alignments of a set, compute the divergence of every column from the composition of the class (Eq. 5) with
a second mesophile sample as control, and write one row per family. The variants differ in how the classes are
defined (measured or predicted temperatures, bins of temperature, the ladder of sample sizes, classes of genomes by
a covariate, temperature crossed with a covariate). Output: `results/counts/`. The README has a table of launchers
and outputs. Section 2 of this notebook reran `analyze.py` for one family.

**06_covariates: properties of genomes.** Genome size, the number of KEGG orthologs, lifestyle and predicted oxygen
use, and the rate of the marker proteins of each lineage relative to its phylum
(`tree_rate.py`, output `data/rate_cov.tsv`) and RED (`tree_red.py`). These define the classes of SI Figs. S9 and
S10 and the bands of rate of Fig. 3. See `code/pipeline/06_covariates/README.md`, which also names the tables whose
writer was not recorded.

**07_ratefit: rate against stationary profiles.** `rf2.py` holds the model of the paper (the bank of 64 profiles,
one rate per class on a tree in RED or on the dated tree, simulation of alignments). `axis.py` draws the samples of
one family, fits this model, and runs IQ-TREE with the profiles as a frequency mixture for the fits with free
branch lengths (IQ-TREE 3.0.1 for the windows and the comparison among mesophiles, 2.3.6 for the pooled design and
the controls). `launch_win4.sh` submits the windows and their checks, `collect3.sh` gathers the tables, and
`replay4.py` writes the lists of genomes drawn. Input: the alignments, `data/red_tree.npz`, `data/bank64.npy`.
Output: `results/ratefit/` (`out2_deigo`, `out2_sims_fits`, `out3`). Section 5 of this notebook reran one fit.

**08_plm_structure: language models, structures and burial.** For a subset of sequences per family, structures are
predicted with OmegaFold, every single substitution is scored with ProSST and ESM-IF1 on GPUs, and the substitutions
accepted between pairs of sequences are collected with their scores (`accept_curves2.py`). `struct_burial.py` maps
alignment columns to contact numbers in AlphaFold models. Output: `results/plm/` and `data/structure/`, which SI
Figs. S1 (panels c and d) and S8 read. See `code/pipeline/08_plm_structure/README.md`.

**09_dnds: pairwise dN/dS.** Codon alignments of pairs of nearest genomes are analysed with PAML 4.10.10 (codeml
and yn00), in arrays over the parts of the proteome database, and summarised by the regressions of SI Fig. S7 and
of panel c of SI Fig. S10. Output: `results/dnds/summary_*.txt`. See `code/pipeline/09_dnds/README.md`.

### The data archive

The sequences are too large for the repository and are attached to the release as an archive. The next cell prints
the section of the top-level `README.md` that lists its files: for each of the three sets the unaligned sequences
and the MAFFT alignments of every family (`sequences/<set>/fasta` and `sequences/<set>/aln`), the table
`family_members_<set>.tsv.gz` that gives for every sequence its genome and its GTDB protein identifier, and the
fitted model of the temperature predictor. With the archive unpacked, steps 05 and 07 can be rerun on any family as
sections 2 and 5 did for COG0290.
""")

code(r"""
# the description of the data archive in the top-level README.md
txt = open('README.md').read(); a = txt.index('## Data archive'); b = txt.index('##', a + 5)
display(Markdown(txt[a:b]))
print('notebook run time: %.0f s' % (time.time() - T_START))
""")

# =====================================================================================================================
nb = new_notebook(cells=CELLS, metadata={'kernelspec': {'display_name': 'Python 3', 'language': 'python', 'name': 'python3'},
                                         'language_info': {'name': 'python'}})
out = os.path.join(HERE, 'thermo_bits.ipynb')
nbformat.write(nb, out)
print('wrote %s: %d cells (%d markdown, %d code)' % (os.path.basename(out), len(CELLS), sum(c.cell_type == 'markdown' for c in CELLS), sum(c.cell_type == 'code' for c in CELLS)))

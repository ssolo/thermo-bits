#!/usr/bin/env python3
"""Writes CLAUDE.md, the project context for Claude Code, from four sources so that it stays in step with them:
docs/context_head.md (text), docs/paper_map.tsv (figures, tables and sections of the manuscript as numbered in print),
docs/provenance_map.tsv (script and inputs of each), run_all.sh (steps) and notebooks/ (sections of the notebook).
usage: python3 docs/build_context.py [--paper <dir with thermo_bits_pnas{,_SI}.tex and .aux>] [--check]
  --paper   first rewrite docs/paper_map.tsv from the manuscript (after it was compiled)
  --check   write nothing; exit 1 if CLAUDE.md or docs/paper_map.tsv is out of date, if the SI numbers of the notebook
            differ from the manuscript, or if a figure or table of the manuscript has no row in the provenance map
ASCII only in the code; the files written are UTF-8."""
import os, re, sys, csv, glob, ast
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
J = lambda *a: os.path.join(ROOT, *a)
KIND = {'fig': 'figure', 'tab': 'table', 'si': 'section', 'eq': 'equation'}

def detex(s):
    s = re.sub(r'\\cite ?\{[^}]*\}', '', s); s = re.sub(r'\\(emph|mathrm|text|textbf|mathcal)\s*\{([^}]*)\}', r'\2', s)
    for a, b in ((r'\,$^\circ $C', ' deg C'), (r'$^\circ $C', ' deg C'), (r'^\circ ', ' deg '), (r'\Delta \D ', 'Delta D'), (r'\D ', 'D'), (r'\ge ', '>= '),
                 (r'\%', '%'), (r'\,', ' '), ('\\ ', ' '), ('~', ' '), ('$', ''), ('--', '-'), ('{', ''), ('}', '')):
        s = s.replace(a, b)
    return re.sub(r'\s+', ' ', re.sub(r'\\[A-Za-z]+ ?', '', s)).strip()

def braces(s, i):
    # the brace group that starts at s[i] == '{': (content, index after it)
    d = 0
    for j in range(i, len(s)):
        d += (s[j] == '{') - (s[j] == '}')
        if d == 0: return s[i + 1:j], j + 1
    raise ValueError('unbalanced braces')

def read_paper(d):
    rows = []; title = ''
    for doc, stem in (('main', 'thermo_bits_pnas'), ('SI', 'thermo_bits_pnas_SI')):
        tex = open(os.path.join(d, stem + '.tex'), encoding='utf-8').read()
        m = re.search(r'\\title\{', tex)
        if doc == 'main' and m: title = detex(braces(tex, m.end() - 1)[0])
        aux = open(os.path.join(d, stem + '.aux'), encoding='utf-8', errors='replace').read()
        for m in re.finditer(r'\\newlabel\{([^}]*)\}\{', aux):
            label = m.group(1); pre = label.split(':')[0]
            if pre not in KIND or ':' not in label: continue
            body, _ = braces(aux, m.end() - 1); num, i = braces(body, 0); _, i = braces(body, i); cap = braces(body, i)[0]
            text = '' if pre == 'eq' else re.split(r'(?<=[a-z\)])\. (?=[A-Z\(])', detex(cap))[0].rstrip('.')
            kind = 'subsection' if pre == 'si' and '.' in num else KIND[pre]
            rows.append((doc, kind, num, label, text))
    return title, rows

def write_map(title, rows):
    with open(J('docs', 'paper_map.tsv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(('document', 'kind', 'number', 'label', 'title'))
        w.writerow(('main', 'title', '', '', title)); w.writerows(rows)

def read_map():
    with open(J('docs', 'paper_map.tsv'), encoding='utf-8') as f: r = list(csv.reader(f, delimiter='\t'))[1:]
    return r[0][4], [tuple(x) for x in r[1:]]

def name(doc, kind, num):
    return {'figure': 'Fig. %s', 'table': 'Table %s', 'section': 'section %s', 'equation': 'Eq. %s'}[kind] % num if doc == 'main' else \
           {'figure': 'SI Fig. %s', 'table': 'SI Table %s', 'section': 'SI section %s', 'equation': 'SI Eq. %s'}[kind] % num

def build(problems):
    title, rows = read_map()
    with open(J('docs', 'provenance_map.tsv'), encoding='utf-8') as f: prov = list(csv.DictReader(f, delimiter='\t'))
    secs = sorted(glob.glob(J('notebooks', 'sections', 'sec*.py'))); src = {os.path.basename(f): open(f, encoding='utf-8').read() for f in secs}
    nb = open(J('notebooks', 'build_notebook.py'), encoding='utf-8').read()
    # numbers of the SI in the notebook against the manuscript
    for var, kind in (('SI_TAB', 'table'), ('SI_SEC', 'section')):
        m = re.search(var + r' = (\{.*?\})', nb, re.S); have = ast.literal_eval(m.group(1)) if m else {}
        want = {r[3]: r[2] for r in rows if r[0] == 'SI' and r[1] == kind}
        if have != want: problems.append('%s of notebooks/build_notebook.py differs from docs/paper_map.tsv: %s' % (var, sorted(set(have.items()) ^ set(want.items()))))
    out = [open(J('docs', 'context_head.md'), encoding='utf-8').read().replace('{TITLE}', title).rstrip('\n'), '', '## Map of the paper', '',
           'One row per figure and table of the manuscript, as numbered in print. Script: what `run_all.sh` runs for it. Notebook:',
           'the section file under `notebooks/sections/` that recomputes it. Inputs and outputs of every script are in',
           '`docs/provenance_map.tsv` (column `inputs`), which also has the rows of the analysis products and of numbers quoted in the text.', '',
           '| item | label | script | notebook | title |', '|---|---|---|---|---|']
    for doc, kind, num, label, text in rows:
        if kind not in ('figure', 'table'): continue
        p = [r for r in prov if re.search(r'(^|[ ,])' + re.escape(label) + r'($|[ ,])', r['label'])]
        if not p: problems.append('%s (%s) has no row in docs/provenance_map.tsv' % (name(doc, kind, num), label))
        script = '; '.join('`%s`' % x for x in re.findall(r'code/[A-Za-z0-9_/]+\.py', p[0]['script'])) if p else ''
        pat = re.escape(label) + r'(?![a-z])|' + (r'(?<!SI )Fig\. %s\b' if doc == 'main' else (r'Table %s\b' if kind == 'table' else r'Fig\. %s\b')) % re.escape(num)
        n = {k: len(re.findall(pat, v)) for k, v in src.items()}; best = max(n, key=n.get) if n and max(n.values()) else ''
        if doc == 'SI' and kind == 'figure' and best:      # SI figures: the section that calls provenance() for it, if any
            own = [k for k, v in src.items() if "provenance('%s')" % label in v]; best = own[0] if own else best
        out.append('| %s | `%s` | %s | %s | %s |' % (name(doc, kind, num), label, script, '`%s`' % best if best else 'printout only', text[:110]))
    out += ['', '## Sections of the paper and of the notebook', '', '| SI section | label | title |', '|---|---|---|']
    out += ['| %s | `%s` | %s |' % (num, label, text) for doc, kind, num, label, text in rows if doc == 'SI' and kind in ('section', 'subsection')]
    out += ['', 'Notebook: sections 0 (setup), 1 (data), 2 (the quantity measured, one family step by step), 5 (one fit rerun) and 6',
            '(pipeline) are in `notebooks/build_notebook.py`; sections 3 (main figures) and 4 (SI) are the files below. The data frames of a',
            'section share a prefix and stay in the kernel.', '', '| file | covers | data frames | lines | asserts |', '|---|---|---|---|---|']
    for k, v in src.items():
        head = [h for h in re.findall(r'^### (.*)$', v, re.M)]; pre = re.findall(r'^([a-z0-9]+)_[A-Za-z0-9_]* = ', v, re.M)
        out.append('| `notebooks/sections/%s` | %s | `%s_*` | %d | %d |' % (k, '; '.join(re.sub(r'^((?:SI section |Fig\. )\S+?)\..*$', r'\1', h.strip()) for h in head), '_*`, `'.join(sorted(x for x in set(pre) if pre.count(x) >= 5)) or (max(set(pre), key=pre.count) if pre else ''), v.count('\n'), len(re.findall(r'^\s*assert ', v, re.M))))
    steps = re.findall(r'^step +"?([^";]+)"?; +\$PY +(\S+)(.*)$', open(J('run_all.sh'), encoding='utf-8').read(), re.M)
    out += ['', '## Steps of `run_all.sh`', '', 'In order (the order matters: `windows.json` first). `$A` = `code/analysis`, `$F` = `code/figures`, `$P5`, `$P7` =',
            '`code/pipeline/05_counts`, `07_ratefit`; printouts go to `results/analysis/`.', '', '| step | script | writes |', '|---|---|---|']
    for st, sc, rest in steps:
        w = re.search(r'> *\$O/(\S+)', rest); c = re.search(r'#\s*(?:->)?\s*(.*)$', rest); fig = re.search(r'(figures/\S+)', rest)
        out.append('| %s | `%s` | %s |' % (st.strip(), sc, '; '.join(x for x in ('`results/analysis/%s`' % w.group(1) if w else '', '`%s.pdf`' % fig.group(1) if fig else '', c.group(1).strip() if c else '') if x)))
    return '\n'.join(out) + '\n'

if __name__ == '__main__':
    a = sys.argv[1:]; check = '--check' in a; problems = []
    if '--paper' in a:
        title, rows = read_paper(a[a.index('--paper') + 1])
        if check:
            if (title, rows) != read_map(): problems.append('docs/paper_map.tsv differs from the manuscript')
        else: write_map(title, rows)
    text = build(problems); p = J('CLAUDE.md')
    if check:
        if not os.path.exists(p) or open(p, encoding='utf-8').read() != text: problems.append('CLAUDE.md is out of date: run python3 docs/build_context.py')
    else: open(p, 'w', encoding='utf-8').write(text)
    for x in problems: print('PROBLEM:', x)
    print('CLAUDE.md %s (%d lines)' % ('checked' if check else 'written', text.count('\n')))
    sys.exit(1 if problems else 0)

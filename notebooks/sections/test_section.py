#!/usr/bin/env python3
"""Builds and executes a test notebook: the setup cells of build_notebook.py (section 0) followed by one or more
section files. usage: python3 notebooks/sections/test_section.py <out dir> <section file> [...]   ASCII only."""
import os, sys, subprocess, nbformat
from nbformat.v4 import new_notebook
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
src = open(os.path.join(HERE, '..', 'build_notebook.py')).read()
head = src.split('# ' + '=' * 117)[0:2]            # preamble and section 0
ns = {'__file__': os.path.join(HERE, '..', 'build_notebook.py')}
exec(compile(('# ' + '=' * 117).join(head), 'build_notebook_head', 'exec'), ns)
for f in sys.argv[2:]: exec(compile(open(f).read(), f, 'exec'), ns)
out = os.path.abspath(sys.argv[1]); os.makedirs(out, exist_ok=True); stem = os.path.basename(sys.argv[2])[:-3]
nb = new_notebook(cells=ns['CELLS'], metadata={'kernelspec': {'display_name': 'Python 3', 'language': 'python', 'name': 'python3'}})
p = os.path.join(out, stem + '.ipynb'); nbformat.write(nb, p)
r = subprocess.run([sys.executable, '-m', 'jupyter', 'nbconvert', '--to', 'notebook', '--execute', '--inplace', '--ExecutePreprocessor.timeout=900', p], cwd=ROOT, env=dict(os.environ, THERMO_BITS_ROOT=ROOT))
print('executed' if r.returncode == 0 else 'FAILED', p); sys.exit(r.returncode)

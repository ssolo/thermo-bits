# The notebook

`thermo_bits.ipynb` goes through the paper in its own order: the data, the quantity measured (with the counts of one
family worked out step by step), Figs. 1 to 3, the SI Appendix section by section (S2 to S8, with its ten figures and
its tables), one tree fit rerun from an alignment, and a description of the pipeline from the raw data.

Every figure is computed in the kernel. For each one the notebook gives the theory with the equations of the paper,
loads the inputs as data frames, does the computation one step per cell, draws the figure from one data frame, and
checks the result against the numbers stored in the repository. The data frames stay in memory (their names start
with a prefix of the figure: `f1_`, `f2_`, `f3_`, `s1f_`, `s3_`, `s4_`, ...), and every subsection ends with a list of
them, so they can be filtered, grouped and plotted in new cells. The scripts of `code/figures` are not called; the
cells follow them with the same random streams. The fits of substitution models, the language-model scores and the
codeml runs are products of the cluster: the notebook starts from their stored tables and says so at each place.

## How to run

From the root of the repository, with the packages of `requirements.txt` and Jupyter (`nbconvert`, `ipykernel`):

    python3 -m jupyter nbconvert --to notebook --execute --inplace notebooks/thermo_bits.ipynb

or open it in Jupyter and run all cells. The notebook finds the root of the repository from its own location, writes
its temporary files to a temporary directory that it removes, and changes nothing in `code/`, `data/`, `results/`
or `tables/`. It does not write to `figures/` either.

The run takes about a minute and a half on a laptop (Apple M-series), including the reruns below.

## What needs IQ-TREE and MAFFT

Only section 5 uses external programs, and only two parts of it.

- IQ-TREE (`iqtree3` or `iqtree2` on the `PATH` or in `/opt/homebrew/bin`): the fit with free branch lengths of one
  family (COG0290, one draw of the hottest window), compared with the row stored by the cluster run. The stored
  notebook was run with IQ-TREE 3.0.1.
- MAFFT (`mafft`): the alignment of the same family from `data/example_aln/COG0290.fa`, compared with the stored
  alignment `data/testaln/COG0290.aln`. The stored notebook was run with MAFFT 7.526.

If a program is absent the cell says so and the notebook continues. The draw of genomes, the counts and the fit of
our model with one rate per class (`code/pipeline/07_ratefit/rf2.py`) need Python only.

## Regenerating the notebook

The notebook is written by `build_notebook.py`, which holds the cells as text; the figure sections are in
`sections/`, one file per section:

    python3 notebooks/build_notebook.py

writes `thermo_bits.ipynb` without outputs. Execute it as above.

To work on one section, run it alone (with the setup cell) into a directory of your choice:

    python3 notebooks/sections/test_section.py <output directory> notebooks/sections/sec3b_fig3.py

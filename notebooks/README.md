# The notebook

`thermo_bits.ipynb` goes through the paper in its own order: the data, the quantity measured (with the counts of one
family worked out step by step), Figs. 1 to 3, the ten figures and the nine generated tables of the SI, one tree fit
rerun from an alignment, and a description of the pipeline from the raw data. Every figure is drawn by the script of
the repository in `code/figures`, called with the arguments of `run_all.sh`, and written to `figures/`.

## How to run

From the root of the repository, with the packages of `requirements.txt` and Jupyter (`nbconvert`, `ipykernel`):

    python3 -m jupyter nbconvert --to notebook --execute --inplace notebooks/thermo_bits.ipynb

or open it in Jupyter and run all cells. The notebook finds the root of the repository from its own location, writes
its temporary files to a temporary directory that it removes, and changes nothing in `code/`, `data/`, `results/`
or `tables/`. It overwrites the figures in `figures/` with the same figures.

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

The notebook is written by `build_notebook.py`, which holds every cell as text:

    python3 notebooks/build_notebook.py

writes `thermo_bits.ipynb` without outputs. Execute it as above.

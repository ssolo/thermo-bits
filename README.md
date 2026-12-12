# thermo-bits

Data, code and notebook for

> G. J. Szöllősi, *The information that selection maintains in bacterial proteins rises with growth temperature* (manuscript, December 2026).

**Start with the notebook: [`notebooks/thermo_bits.ipynb`](notebooks/thermo_bits.ipynb).** It goes through the paper
in order, main text then SI Appendix, and computes every figure step by step next to the theory: the equations of the
paper, the inputs as data frames, the computation one step per cell, the figure, and a check against the stored
numbers. GitHub shows it with all outputs; run locally (about a minute and a half on a laptop), the data frames
behind every figure stay in memory and can be interrogated. See [`notebooks/README.md`](notebooks/README.md).

We measure how much more information selection maintains in the protein families of thermophile bacteria than in
those of mesophiles, in five windows of growth temperature, and compare it with a model of protein stability. This
repository holds every table behind the figures, the scripts that draw them, the pipeline that produced the
tables from GTDB, the growth temperature predictor, and a master table of all genomes with their inferred
temperatures and genome features.

## Where to start

- `notebooks/thermo_bits.ipynb`: the paper figure by figure, with the theory and references to the main text and
  the SI Appendix; every figure is computed in the kernel from live data frames, and one tree fit is rerun as a
  worked example.
- `CLAUDE.md`: **the context file for Claude Code** (and other coding agents): commands, rules of work, and a map
  from every figure and table of the paper to its script, its notebook section and its printout. It is generated
  (`docs/build_context.py`, last step of `run_all.sh`) from the numbering of the manuscript (`docs/paper_map.tsv`), the
  provenance map and the notebook sections, and `python3 docs/build_context.py --check` fails if it is out of step
  with any of them.
- `DATA.md`: sources of all data (GTDB release 232, eggNOG 5 orthologous groups, measured and predicted growth
  temperatures) and the columns of the master table.
- `data/genomes/master_genomes.tsv.gz`: 124,743 genomes (120,297 bacteria, 4,446 archaea) with taxonomy, quality,
  predicted and measured growth temperature, class in each family set, and the genome features used as covariates.

## Three levels of reproduction

1. **Figures and tables from the derived results** (a laptop, about three minutes):

       python3 -m venv .venv && source .venv/bin/activate
       python -m pip install -r requirements.txt
       bash run_all.sh
       python -m jupyter lab notebooks/thermo_bits.ipynb

   (Python 3.10 to 3.12; a virtual environment, since current Python installations refuse `pip install` outside one.)

   regenerates `results/analysis`, the generated SI tables (`tables/`) and all 13 figures (`figures/`) from `data/`
   and `results/`. `docs/provenance_map.tsv` maps every figure and table to its script and inputs.

2. **Measurements from the sequences** (SLURM arrays): the raw sequences and alignments of the three family sets are
   in the data archive (below). `code/pipeline/04_alignment` to `09_dnds` align them (MAFFT), evaluate the counts,
   and fit the substitution models (IQ-TREE with LG, the bank of 64 profiles and four gamma categories on the fixed
   GTDB topology; our model with a rate per class on RED). The notebook runs one such fit on a laptop.

3. **Everything from GTDB**: `code/pipeline/01_genomes` to `03_families` select genomes and families from the GTDB
   proteome database and predict growth temperatures (`02_ogt`, with the training script of the predictor). Each
   directory has a README with inputs, outputs and command lines; `code/pipeline/config.sh` holds all site-specific
   paths. Third-party inputs that we do not redistribute are listed in `data/THIRD_PARTY.md`.

## Layout

| path | content |
|---|---|
| `code/analysis`, `code/figures` | analysis layer and figure scripts, run by `run_all.sh` |
| `code/pipeline/01_genomes` ... `09_dnds` | the pipeline in order (SLURM launchers and Python) |
| `data/` | master table of genomes and its sources, family lists, profile bank (`bank64.*`), GTDB tree in RED units (`red_tree.npz`), covariates, inputs of the figures |
| `results/` | outputs of the pipeline read by the analysis (per family, class and draw) and the products of `code/analysis` |
| `figures/`, `tables/` | the figures and generated tables as in the paper |
| `notebooks/` | the notebook, its generator and the figure sections (`sections/`) |
| `docs/` | software versions, provenance map, numbering of the manuscript (`paper_map.tsv`), generator of `CLAUDE.md` |
| `CLAUDE.md` | context file for Claude Code, generated |

## Data archive

Too large for the repository, deposited at Zenodo together with a snapshot of this repository
([doi:10.5281/zenodo.24818141](https://doi.org/10.5281/zenodo.24818141)):

| file | content |
|---|---|
| `thermo_bits_sequences_predicted_bacteria.tar.xz` | 866 families, 982,561 sequences of 23,657 genomes: FASTA and MAFFT alignments |
| `thermo_bits_sequences_measured_bacteria.tar.xz` | 507 families, 239,424 sequences of 2,739 genomes with measured temperatures |
| `thermo_bits_sequences_archaea.tar.xz` | 513 families, 119,742 sequences of 562 genomes |
| `family_members_<set>.tsv.gz` | for every sequence: family, genome, GTDB protein identifier, contig, coordinates, strand, length, MD5, eggNOG groups, KEGG orthologue, Pfam domains |
| `ogt_model.tar.xz` | the fitted growth temperature predictor and the tables of its held-out splits |
| `regression_rows_n8.tsv.gz` | information per domain and mean covariates of every family in each of 2000 random samples of genomes (one row per family and sample), the input of `code/pipeline/09_dnds/reg_fit2.py`, which writes `results/dnds/summary_regression4.txt` from it |
| `dnds_pairs_all.tsv.gz` | pairwise dN/dS of 132,130 GTDB species representatives against their nearest genome (codeml and yn00; gene sets all, core, ribosomal), written by `code/pipeline/09_dnds/dnds_all_summ.py` |

FASTA headers read `>genome|temperature|class|phylum|order|genus`.

## What is not here

- The trees fitted by IQ-TREE are not stored, only tree lengths, gamma shapes, likelihoods and the information per
  family, class and draw (`results/ratefit`), together with the genomes of every draw, so that each fit can be rerun
  from the alignments of the data archive.

## Contact

Gergely J. Szöllősi, Model-Based Evolutionary Genomics Unit, Okinawa Institute of Science and Technology.

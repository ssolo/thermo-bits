# Software and versions

Versions are those recorded in the logs and launchers of the runs of the paper. Where a version was not recorded we
say so.

| step | software | version | where |
|---|---|---|---|
| genomes, proteins, taxonomy, reference tree | GTDB | release 232 (released 15 Apr 2026) | downloaded, see `DATA.md` |
| queries of the proteome database | DuckDB | 1.5.4 | Deigo |
| homology groups | eggNOG-mapper (diamond mode), eggNOG 5.0.2 data | version of eggNOG-mapper not recorded | annotation of the proteome database |
| growth temperature predictor | Python 3.11.4, xgboost 3.1.1, scikit-learn 1.6.1, numpy 2.2.3, pandas 2.2.3 | | Deigo, `code/pipeline/02_ogt` |
| alignment | MAFFT `--auto` | 7.526 | Deigo, `code/pipeline/04_alignment` |
| fits with free branch lengths | IQ-TREE | 3.0.1 (windows, comparison among mesophiles), 2.3.6 (pooled design, controls) | Deigo and a Mac, `code/pipeline/07_ratefit` |
| rate per class on RED, counts, simulations | Python 3.11.4, numpy | | Deigo, `code/pipeline/05_counts`, `07_ratefit` |
| dN/dS | PAML | 4.10.10 | Deigo, `code/pipeline/09_dnds` |
| structures | OmegaFold (`--model 1`, release1 weights) | | Saion, `code/pipeline/08_plm_structure` |
| scores of substitutions | ProSST-2048, ESM-IF1 (`esm_if1_gvp4_t16_142M_UR50`), torch 2.6.0+cu124 | | Saion, `code/pipeline/08_plm_structure` |
| analysis, tables, figures, notebook | Python 3.10.6, numpy 2.2.6, pandas 2.2.3, matplotlib 3.10.0, scipy 1.15.3, biopython 1.79 | | a Mac, `run_all.sh`, `notebooks/` |
| worked example of the notebook | IQ-TREE 3.0.1 (macOS ARM), MAFFT 7.526 | | a Mac |

`requirements.txt` lists the Python packages of the last two rows.

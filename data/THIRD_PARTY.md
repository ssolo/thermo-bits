# Third-party inputs that are not in this repository

These files were downloaded from their publishers and are not redistributed here. None of them is read by
`run_all.sh` (the analysis and figure scripts run from `data/` and `results/` alone); they are inputs of the cluster
pipeline in `code/pipeline`. Sizes and MD5 sums are those of the copies used; release or version is given only where
the project recorded it.

| input | what it is | read by | where to put it |
|---|---|---|---|
| `Figure3_timetree.nwk` (50,710 bytes, MD5 a57e158a794cb8466e4a1399cd1c5e28) | dated tree of Bacteria, supplementary material of Davin et al. 2025, "A geological timescale for bacterial evolution and oxygen adaptation" | `07_ratefit/rf2.py`, `axis.py`, `design_stats.py` for runs with `--time CHRONO` (with `data/chrono_tips.tsv`) | `data/Figure3_timetree.nwk` (that is, `$THERMO_BITS_DATA`) |
| `dl_davin/` (the other supplementary files of Davin et al. 2025: `MDF.xlsx`, `ReferenceTree.nwk`, `timetrees.zip`) | the training set of the oxygen predictor is that of Davin et al. 2025 (docstring of `oxygen_predict.py`); the file it was taken from and the script that wrote `ox/aer_train.npz` were not recorded | `06_covariates/oxygen_predict.py` reads `ox/aer_train.npz` | `$THERMO_WORK/ox/aer_train.npz` |
| `bac120.tree.gz` (2,462,421 bytes, MD5 58a23a44a2c51b0f69f58e2484aed437) | GTDB bacterial reference tree, release 232 (the `VERSION.txt` downloaded with it reads v232, released Apr 15, 2026) | `06_covariates/prep_x.sbatch` (`tree_red.py`), `tree_rate.py`, `07_ratefit/make_red.py`, `09_dnds/nearest_tip.py`, `nearest_tip_all.py`, `next_tip.py` | anywhere; set `GTDB_BAC120_TREE` in `code/pipeline/config.sh` |
| GTDB metadata `bac120_metadata_r232.tsv.gz` | genome properties, isolation source, species clusters | `06_covariates/prep_x.sbatch`, `lifestyle_join.py`, `09_dnds/dnds_partners.py` | anywhere; set `GTDB_META` |
| `lifestyle_dl/madin/condensed_species_NCBI.csv` | trait table of Madin et al. | `06_covariates/lifestyle_join.py` (third argument) | passed on the command line |
| `lifestyle_dl/bacdive/isolation_sources.csv` | BacDive isolation source categories | `06_covariates/lifestyle_classify.py` (second argument) | passed on the command line |
| `lifestyle_dl/gtdb/bac120_metadata_r226.tsv.gz`, `lifestyle_dl/gtdb232/bac120_metadata.tsv.gz` | GTDB metadata, releases 226 and 232 | `06_covariates/lifestyle_join.py` (second argument; which of the two was used is not recorded) | passed on the command line |
| `lifestyle/dl/` (bugphyzz exports v1.2.0, FAPROTAX 1.2.12, ProTraits tables, `symgs_S1.tsv`, `symgs_supp.xlsx`) | trait and metabolism compilations | no script of this repository (the joins that used them were not recorded; see `code/pipeline/06_covariates/README.md`) | - |
| `phydon_dl/phydon_gtdb_ssu_with_OGT.csv`, `phydon_gtdb_ssu_without_OGT.csv` | predicted doubling times (Phydon) for GTDB genomes | no script of this repository (the join that wrote `cov_dt.tsv` was not recorded); the count tables made with them are `results/counts/covariates/res_dt*.tsv` | - |
| `meltome_dl/MOESM3.xlsx`, `MOESM4.xlsx`, `meltome_dl/uniprot/`, `meltome_dl/seq/` | Meltome atlas, Supplementary Tables 1 and 2 of Jarzab et al. 2020, and UniProt tables of the proteomes | `08_plm_structure/meltome.py`, `meltome_fam.py` | passed on the command line |
| Tsuboyama et al. 2023 (`Dataset2_Dataset3` csv, `AlphaFold_model_PDBs`) | measured stability changes of single substitutions | `08_plm_structure/tsu_prep.py` | passed on the command line |
| GTDB proteome database, AFDB structure database | proteins, annotations and structures of GTDB genomes | `01_genomes`, `02_ogt`, `03_families`, `06_covariates`, `08_plm_structure/struct_map.sbatch`, `09_dnds` | `GTDB_PROTEOME_PARQUET`, `GTDB_STRUCTURE_DB` in `config.sh`; see `DATA.md` |

Derived from third-party files and shipped: `data/red_tree.npz` (the bac120 tree in RED units, `make_red.py`),
`data/figdata/fig2_tree.nwk` (the tree drawn in Fig. 2A), `data/chrono_tips.tsv` (tips of the dated tree matched to
genomes), `data/lg.dat` (the LG exchangeabilities).

# 06_covariates: genome covariates for the count designs

Run from `$THERMO_WORK` after sourcing `config.sh`.

| script | does | reads | writes |
|---|---|---|---|
| `prep_x.sbatch` | RED and ancestor chains of every genome (`tree_red.py`), and genome properties from the GTDB metadata | `$GTDB_BAC120_TREE`, `$GTDB_META`, `pred/acc.tsv`, `genomes.tsv` | `chains.tsv`, `cov.tsv` (GC, genome size, coding density, tRNA, SSU and protein counts) |
| `tree_red.py tree.nwk.gz accs.txt out_chains.tsv` | relative evolutionary divergence on the bac120 tree, ancestor chains | tree | `chains.tsv` |
| `tree_rate.py tree.nwk.gz alndir cov_in.tsv cov_out.tsv` | relative substitution rate of each genome on the bac120 tree (tip to ancestor path lengths within order and phylum) | tree, alignments, `cov.tsv` | `cov_rate.tsv` (shipped as `data/rate_cov.tsv`) |
| `lifestyle_join.py cov.tsv bac120_metadata.tsv.gz condensed_species_NCBI.csv out.tsv` | joins the genomes to GTDB metadata (isolation source, category, species taxid) and to the Madin et al. trait table | third-party tables (`data/THIRD_PARTY.md`) | `lifestyle.tsv` |
| `lifestyle_classify.py lifestyle.tsv bacdive_isolation_sources.csv cov_dt2.tsv out_cov.tsv` | habitat and phenotype classes per genome | `lifestyle.tsv`, BacDive isolation sources, `cov_dt2.tsv` | `cov_life.tsv` |
| `extract_ko.sbatch` | KEGG orthologue repertoire of every genome of the covariate table | proteome database | `ko/genome_ko.parquet`, `ko/genome_counts.tsv`, `ko/genome_tax.tsv` |
| `oxygen_predict.sbatch`, `oxygen_predict.py train.npz genome_cog.tsv out.tsv` | root COG repertoire per genome, then the aerobe probability with the training set of Davin et al. 2025 | proteome database, `ox/aer_train.npz` | `ox/genome_cog.tsv`, `ox/p_aerobe.tsv` |

Launchers take no arguments (`sbatch $PIPELINE/06_covariates/prep_x.sbatch`, `extract_ko.sbatch`,
`oxygen_predict.sbatch`). `tree_rate.py`, `lifestyle_join.py` and
`lifestyle_classify.py` are run from the command line; their usage lines are in the docstrings.

`cov_dt.tsv` and `cov_dt2.tsv` are `cov.tsv` with the predicted doubling times (`dt_grodon`, `dt_combo`) of the Phydon
tables (`data/THIRD_PARTY.md`) joined on the accession; `cov_life.tsv`, `cov_life2.tsv` and `cov_life3.tsv` add the
classes of `lifestyle_classify.py`, the KO scores and the aerobe probability. The columns of all of them are in
`data/rate_cov.tsv`.

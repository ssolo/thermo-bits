# 09_dnds: pairwise dN/dS and the excess at matched dN/dS

SLURM arrays over the 400 parts of the proteome database; work directory `$THERMO_WORK/dnds`. Software: PAML 4.10.10
(codeml, yn00), Biopython, pyarrow. Submit from `$THERMO_WORK` after sourcing `config.sh`. The launchers take no
arguments; usage lines of the Python scripts are in their docstrings.

Every genome of GTDB and its nearest neighbour on the bac120 tree (SI Sec. S6, SI Fig. S7a and b):

1. Coding DNA of single-copy KO genes: `dnds_extract_all.sbatch` -> `dnds/ext_all/part_NNNN.parquet`.
2. Pairs: `nearest_tip_all.py` (every tip of the bac120 tree and its nearest tip) -> `dnds/nearest_all.tsv`.
3. Codon alignments and estimates: `dnds_ml_all.sbatch` (`dnds_ml_all.py`; codeml `runmode = -2`, F3x4, and yn00;
   gene sets all, core, ribo) -> `dnds/ml_all/`.
4. Fourfold degenerate sites and codon usage bias: `dnds_4d.sbatch` (`dnds_4d.py`) -> `dnds/d4/`.
5. Summaries: `dnds_all_summ.py` (-> `pairs_all.tsv`, the table `dnds_pairs_all.tsv.gz` of the data archive, and
   `summary_all_gtdb.txt`), `dnds_clean_summ.py` (-> `summary_clean.txt`).
6. Robustness of alignment columns: `robust_cols.sbatch` (`robust_cols.py`), `robust_summ.py` -> `summary_robust.txt`.

The genomes of the family alignments, for the comparisons of information per domain (SI Fig. S7c, SI Fig. S10c):

7. `nearest_tip.py` (nearest tip of each genome of the alignments), `dnds_extract.sbatch` (coding DNA of these genomes
   and their neighbours), `dnds_pairs.sbatch` (`dnds_pairs.py`, Nei and Gojobori counts) with `dnds_summ.py`
   (-> `dnds_genome.tsv`), `dnds_ml.sbatch` (`dnds_ml.py`, codeml and yn00) with `dnds_ml_summ.py`
   (-> `genome_dnds.tsv`, one row per genome).
8. `cov_dnds.py cov_rate.tsv genome_dnds.tsv cov_dnds.tsv`: the covariate table with the column `omega` (codeml, core
   genes, pairs with dS of 0.1 to 1.2).
9. Information per domain inside classes of dN/dS: `analyze_dnds.sbatch` (`analyze_x3.py` with the column `omega` of
   `cov_dnds.tsv`) -> `bd/res_*.tsv`; the rows printed by `05_counts/summ_res.py` are at the end of
   `summary_all_gtdb.txt`.
10. Regression on temperature, genome size, GC and dN/dS together: `analyze_reg2.sbatch` (`analyze_reg2.py`),
   `reg_fit2.py res_n8.tsv.gz` -> `summary_regression4.txt`. The rows of the 80 array tasks, concatenated, are
   `regression_rows_n8.tsv.gz` of the data archive; `reg_fit2.py regression_rows_n8.tsv.gz` reproduces the summary.

The summary files are in `results/dnds/`; the numbers of SI Fig. S7 (`code/figures/figS4.py`) and of panel c of
SI Fig. S10 (`code/figures/figS3.py`) are taken from them.

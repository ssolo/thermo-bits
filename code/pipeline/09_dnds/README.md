# 09_dnds: pairwise dN/dS and the excess at matched dN/dS

Deigo, arrays over the 400 parts of the proteome database; work directory `$THERMO_WORK/dnds`. Software: PAML 4.10.10
(codeml, yn00), Biopython, pyarrow. Submit from `$THERMO_WORK` after sourcing `config.sh`.

Order of the steps (as in the notes written with the runs, 23 Nov 2026):

1. Coding DNA of single-copy KO genes: `dnds_extract_all.sbatch` (every genome; `dnds_extract.sbatch` for the first
   run on our genomes and their neighbours) -> `dnds/ext_all/part_NNNN.parquet`.
2. Pairs: `nearest_tip_all.py` (every tip of the bac120 tree and its nearest tip; `nearest_tip.py` for our genomes)
   -> `dnds/nearest_all.tsv`. `next_tip.py` and `dnds_next_pick.py` with `dnds_ml_next.sbatch <tag>` give the next
   partner up the tree where the nearest genome is too close.
3. Codon alignments and estimates: `dnds_ml_all.sbatch` (`dnds_ml_all.py`; codeml `runmode = -2`, F3x4, and yn00;
   gene sets all, core, ribo) -> `dnds/ml_all/`; `dnds_ml_arc.sbatch` for the Archaea; `dnds_ml.sbatch`
   (`dnds_ml.py`) and `dnds_pairs.sbatch` (`dnds_pairs.py`, Nei and Gojobori counts) are the first run.
4. Fourfold degenerate sites and codon usage bias: `dnds_4d.sbatch` (`dnds_4d.py`) -> `dnds/d4/`.
5. Same-species pairs: `dnds_partners.py`, `dnds_species.sbatch` (`dnds_species.py`; fetches assemblies from NCBI).
6. Summaries: `dnds_summ.py`, `dnds_ml_summ.py`, `dnds_all_summ.py` (-> `pairs_all.tsv`, `summary_all_gtdb.txt`),
   `dnds_clean_summ.py` (-> `summary_clean.txt`), `dnds_species_summ.py`.
7. Information per domain against dN/dS: `analyze_dnds.sbatch` and `analyze_dnds_trend.sbatch` (`analyze_x3.py` with
   the column `omega` of `cov_dnds.tsv`) -> `dnds/res_*.tsv`, summarised in `summary_all_gtdb.txt` and
   `summary_bits_trend.txt`.
8. Robustness of alignment columns: `robust_cols.sbatch` (`robust_cols.py`), `robust_summ.py` -> `summary_robust.txt`.
9. Regression on temperature, genome size, GC and dN/dS together: `analyze_reg2.sbatch` (`analyze_reg2.py`),
   `reg_fit2.py res_n8.tsv.gz` -> `summary_regression4.txt`.

The launchers take no arguments except `dnds_ml_next.sbatch <tag>`; usage lines of the Python scripts are in their
docstrings. The summary files are in `results/dnds/`; the numbers of SI Fig. S4 (`code/figures/figS4.py`) and of
panel c of the cross-design figure (`code/figures/figS3.py`) were copied from them by hand.

Not recorded: the join that wrote `cov_dnds.tsv` (covariate table with the column `omega`), and the lists
`dnds/core_kos.txt` and `dnds/ribosomal_kos.txt`.

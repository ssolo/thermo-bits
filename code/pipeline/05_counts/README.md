# 05_counts: information per domain from amino-acid counts

Every script samples n genomes per class from the alignments of one family set, computes the information per column
against the class background (plug-in, with a second mesophile sample as control) and writes one row per family.
Run under SLURM (arrays of single-core tasks; `module load python/3.11.4` where the launcher says so), from
`$THERMO_WORK` after sourcing `config.sh`. All launchers are resume-safe (a finished output is skipped) and take no
arguments unless stated; the array indices in each launcher are the record of the runs.

| launcher (array) | script | design | output in `$THERMO_WORK` | copy in `results/counts/` |
|---|---|---|---|---|
| `analyze.sbatch` (0-3) | `analyze.py alndir out.tsv [n] [reps] [hotbins]` | measured temperatures, n genomes from n orders, orders-per-phylum profile matched | `res_bac_{hot60,warm50,cold}.tsv`, `res_arc_hot60.tsv` | `measured/` |
| `analyze_pred.sbatch` (0-5) | `analyze.py` | the same on the predicted-temperature set, n = 8 and 16 | `pred/res_*.tsv` | `predicted/` |
| `analyze_sp.sbatch` (0-6) | `analyze_sp.py` | one genome from each of the same n phyla in both classes | `sp/res_{meas,pred}_bac_*.tsv` | `time_matched/` |
| `analyze_n.sbatch` (0-29) | `analyze_n.py alndir out.tsv nmax reps hotbins [task ntasks]` | series in n up to 64, 128, 256 with the Miller-Madow correction | `nl/res_ladder_nmax<N>.part<k>.tsv` (parts concatenated) | `ladder/` |
| `analyze_tb.sbatch [alndir] [tag] [n]` (0-8) | `analyze_tb.py alndir out.tsv n reps hot_lo-hot_hi meso_lo-meso_hi` | bins of growth temperature | `tb/res_<tag>_n<n>_<hot>_vs_<meso>.tsv` | `temp_bins/` |
| `analyze_arc2.sbatch` (0-3) | `analyze_wp.py` | Archaea, units (GTDB families) matched within phyla; task 3 at 75 C and above | `arc2/res_arc_wp_*.tsv` | `archaea_within_phylum/` |
| `analyze_x.sbatch` (0-13) | `analyze_x.py alndir out.tsv n reps specA specB chains|- cov|- [task ntasks]` | matched divergence time (chains.tsv) for temperature; quartiles of GC, genome size, coding density, tRNA, protein count among mesophiles | `x/res_<tag>.tsv` | `tree_matched/` (tags `tm_*`), `covariates/` |
| `analyze_size.sbatch` (0-15) | `analyze_x.py` | octiles of genome size and GC among mesophiles | `x/res_oct_*.tsv` | `covariates/` |
| `analyze_dt.sbatch` (0-3) | `analyze_x.py` with `cov_dt.tsv` | slow against fast doubling among mesophiles | `x/res_dt*.tsv` | `covariates/` |
| `analyze_x2.sbatch` (0-8) | `analyze_x2.py` with `cov_dt2.tsv` | the same with further covariates | `x2/res_*.tsv` | `covariates/x2/` |
| `analyze_life.sbatch` (0-21), `analyze_life2.sbatch` (0-10), `analyze_life3.sbatch` (0-8) | `analyze_x2.py` with `cov_life.tsv`, `cov_life2.tsv`, `cov_life3.tsv` | habitat, metabolism (KO scores) and oxygen classes | `life/res_*.tsv` | `lifestyle/` |
| `analyze_mp.sbatch [alndir] [tag]` (0-39) | `analyze_mp.py alndir out.tsv n reps hotbins [task ntasks]` | n = 8, 16, 32, 64 genomes per class, eggNOG families (`cog`) and Pfam domains (`pfam`) | `mp/res_<tag>_hot60_n<n>.part<k>.tsv` (parts concatenated) | `large_n/`, `pfam/` |
| `analyze_shuf.sbatch` (0-19) | `analyze_shuf.py` | the design of `analyze_mp.py`, with the column entropies after the residues of every sequence are permuted among its aligned positions (columns `Hs_*`) | `shuf/res_cog_n<n>.part<k>.tsv` (parts concatenated) | `permutation/` |
| `analyze_cross.sbatch` (0-28) | `analyze_x2.py` with `cov_life3.tsv` | classes crossed with temperature | `cross/res_*.tsv` | `cross/` |

Summaries (print to the terminal):

    python3 $PIPELINE/05_counts/summ_res.py res1.tsv [res2.tsv ...]    # median excess per family, bootstrap over families
    python3 $PIPELINE/05_counts/ladder_summ.py nl                      # series in n and the extrapolation to infinite n

The outputs in `results/counts/temp_bins` come from runs with n = 6 and n = 8 (third argument of `analyze_tb.sbatch`); the file names
record the arguments.

Covariate tables read here are made in `06_covariates`.

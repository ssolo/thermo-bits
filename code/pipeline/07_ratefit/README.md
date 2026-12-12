# 07_ratefit: substitution rate against stationary profiles (rf2), IQ-TREE fits, simulations

Run under SLURM (`module load python/3.11.4`, `iqtree2/2.3.6` or `iqtree3/3.0.1` as written in each launcher); the
scripts named `*_runB.sh` run the same fits without a scheduler, with IQ-TREE 3.0.1.

## Run directory

All launchers `cd $THERMO_WORK/ratefit` and use relative paths there. Before the first run:

    source code/pipeline/config.sh
    mkdir -p $THERMO_WORK/ratefit/{logs,out2,out3} && cd $THERMO_WORK/ratefit
    ln -s $THERMO_BITS_DATA/cogs_all.txt $THERMO_BITS_DATA/rate_cov.tsv .

The alignments are read from `$THERMO_WORK/pred/fam_Bacteria/aln` (`../pred/fam_Bacteria/aln`). The Python scripts
read their fixed inputs from `$THERMO_BITS_DATA` (default: `data/` of this repository): `red_tree.npz`,
`chrono_tips.tsv`, `lg.dat`, `bank64.npy`, `bank64.nex`, `bank64_w.npy`, `rate_cov.tsv`, and, for runs on the dated
tree (`--time CHRONO`), `Figure3_timetree.nwk` (third party, see `data/THIRD_PARTY.md`).

## Scripts

| script | does |
|---|---|
| `tree.py` | Newick parser, RED, tree utilities (imported) |
| `make_red.py bac120.tree.gz out_red.npz` | GTDB bac120 tree with branch lengths in RED units -> `data/red_tree.npz` |
| `bank.py alndir K out.npy [max columns] [temperature bins]` | bank of K amino-acid profiles (EM of a mixture of multinomials over alignment columns) -> `bank64.npy`, `bank32.npy`, `bank128.npy`, `bank64_meso.npy` |
| `bank_nexus.py bank.npy out.nex` | the bank as an IQ-TREE models file -> `bank64.nex` |
| `rf2.py`, `rf2.sbatch <mode> <outdir> <cog list> <families per task> [options]` | the model of the paper: a rate per class and stationary profiles from the bank, on a fixed time tree; modes `fit` and `sim` -> `out2/fit_*`, `out2/sim_*` |
| `axis.py`, `axis.sbatch <seed> <cog list> <per task> [CHRONO|RED] [tm|mm|sf] ...` | the same samples fitted with rf2 on every tree and with IQ-TREE (tree scaled, free branch lengths) -> `out2/axis_s*`, `out2/axisR_s*` |
| `run3.sbatch`, `run3p.sbatch`, `launch_win4.sh <set>` | windows of growth temperature and the checks of 3 Dec 2026 (`axis.py --design RED --classes tm --lean`, `jack_win.py`) -> `out3/<run>`; sets and options in the header of `launch_win4.sh` |
| `jack_win.py` | jackknife over phyla in the windows (free branch lengths) |
| `collect3.sh` | one file per run directory of `out3` -> `out3/cat` (shipped in `results/ratefit/out3/cat`) |
| `replay4.py`, `axis_replay.py`, `design_stats.py` (+ `.sbatch`) | replay the draws of genomes of finished runs without fitting (which genomes, temperatures, rates) -> `out3/draws`, design tables |
| `simiq.py`, `simiq.sbatch` | estimators on alignments simulated under the fitted model, including IQ-TREE with free branch lengths |
| `hbsim.py`, `hbsim.sbatch`, `hbsimiq.sbatch` | simulations under mutation-selection dynamics (Halpern and Bruno), refitted |
| `rate_sim.py`, `rate_sim.sbatch` | does IQ-TREE with free branch lengths recover a known rate ratio: alignments simulated on the trees of real samples with the thermophile rate at 0.7 times the mesophile rate, refitted (SI Table S15) |
| `geneaxis.py`, `geneaxis.sbatch` | species tree against gene trees on the main-design samples |
| `run_gc_runB.sh`, `run_ref_runB.sh`, `run_tb_runB.sh` | GC bands, their reference, and temperature bands without a scheduler (`out2_runB`) |
| `*_summ.py` | summaries printed to the terminal: `rf2_summ.py out2`, `axis_summ.py out2 [seeds] [prefix]`, `simiq_summ.py out2/simiq_s<seed>`, `hb_summ.py out2/hbsim_e<eps>_s<seed> ...`, `rate_sim_summ.py out2/ratesim_s<seed>`, `design_summ.py a.tsv b.tsv`, `gene_summ.py`, `gc_summ.py`, `gc_summ2.py`, `tb_summ.py` |

## What was submitted

The launchers are the record of the submissions (each is `bash $PIPELINE/07_ratefit/launchN.sh`):

| launcher | runs |
|---|---|
| `launch2.sh` | banks of 32, 128 and mesophile-only profiles; `fit_LG_{RED,CHRONO}_{tm,mm}`, `fit_F81_CHRONO_tm`, `fit_LG_RED_tm_{seed2,K32,K128,mesobank}`; simulations `sim_LG_RED`, `sim_LG_RED_clock03`, `sim_LG_RED_offbank50`, `sim_LG_CHRONO` (150 families of `cogs_sim3.txt`) |
| `launch3.sh` | symmetric mesophile controls `fit_LG_{RED,CHRONO}_mm_sym`; leave one phylum out `fit_LG_{RED,CHRONO}_tm_no<phylum>` |
| `launch4.sh` | further draws: `..._tm_seed{2001,3001,4001}`, `..._mm_sym_seed{5001,6001}` |
| `launch5.sh` | dated-tree design on every tree: `axis_s{7001,8001,9001}` |
| `launch7.sh` | main (RED) design: `axisR_s{7101,8101,9101}` |
| `launch8.sh` | windows 50-60, 60-70, >= 70 C (`fit_LG_RED_t*_s{21001,22001}`), class weights (`fit_LG_RED_tm_w_s*`), slow against fast mesophiles (`fit_LG_RED_sf_s*`) |
| `launch9.sh` | Halpern-Bruno simulations, eps 0.04 (seed 31001) and 0.15 (seed 32001) |
| `launch10.sh` | gene trees (`geneaxis.sbatch`, seeds 7101, 8101), a gamma shape per class (`fit_LG_RED_tm_a2_s*`), bridging design (`fit_LG_RED_tm_o4g1_s*`) |
| `launch11.sh` | GC bands (seeds 61001, 62001) |
| `launch_win4.sh <set> [partition]` | sets `n14`, `hot`, `v2`, `w32`, `jack`, `meso`, `mesofree`, `mesobal`, `mesomatch` -> `out3/` |

The run directories `axisR_s{7201,8201}_mm`, `axisR_s{7301,8301}_sf`, `axisR_s{7401,8401}_r{slow,mid,fast}_o4` and
`axisR_s{7601,8601}_ls` of `results/ratefit` were submitted with `axis.sbatch` and the positional arguments of its
usage line. `bank64.npy` is the K = 64 bank (`bank.py` as in `launch2.sh` with K 64). The inputs `chrono_tips.tsv`,
`cogs_all.txt` and `lg.dat` are in `data/`.

## Differences from the scripts as run

Paths only: absolute paths became the variables of `config.sh`; scripts are called as `$PIPELINE/07_ratefit/<name>`
instead of from the run directory; fixed inputs are read from `$THERMO_BITS_DATA`; `#SBATCH -o` paths are relative to
the submit directory (`logs/`); the `*_runB.sh` scripts `cd "$THERMO_WORK/ratefit"` instead of their own directory. The default
rate table of `rf2.py` (`../rate/cov_rate.tsv`) is `data/rate_cov.tsv`, the same file.

## Known limitation

`axis.py` builds the dated tree (`rf2.Chrono`) at start-up whatever the design, so it needs
`Figure3_timetree.nwk` of Davin et al. 2025 (third party, not shipped, see `data/THIRD_PARTY.md`) in
`$THERMO_BITS_DATA` even for `--design RED`. The notebook reruns a fit of the windows through `rf2.py` and `tree.py`
directly and does not need the file.

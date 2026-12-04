# Port report

Port of the code and derived results behind the paper from the working project (`thermophily/`, below R) into this
repository. Written on 4 Dec 2026. Only what was run and checked is stated; everything else is marked.

## What was done

- `code/paths.py`: one module with every location the locally-run code reads or writes (root from the file location,
  or `THERMO_BITS_ROOT`).
- `code/analysis` (19 scripts and `physics/window.py`) and `code/figures` (13 figure scripts and 4 helper modules):
  copied from `R/paper/pnas/analysis`, `R/paper/pnas`, `R/paper`, `R/paper/figdata`; only path handling and argument
  defaults changed (see Deviations).
- `code/pipeline/01_genomes` to `09_dnds` (not `02_ogt`): the cluster scripts, with every hard-coded cluster path
  replaced by a variable of `code/pipeline/config.sh`; scheduler directives and module names kept; a README.md per
  directory with scripts, inputs and outputs, and the command lines as far as launchers recorded them.
- `data/`: small inputs read by the local code or by the rate fits; `data/THIRD_PARTY.md` lists what is not shipped.
- `results/`: cluster outputs read by the local code (`counts`, `ratefit`, `plm`, `dnds`) and the products of
  `code/analysis` (`analysis`).
- `run_all.sh`: analysis layer, generated tables, all figures.
- `docs/provenance_map.tsv`: one row per figure, generated table, analysis product and hand-typed table.

## Acceptance tests

Interpreter: pyenv python3 3.10.6, numpy 2.2.6 (the first `python3` on the PATH).

1. `bash run_all.sh` from a clean shell (`env -i HOME=... PATH=<pyenv shims>:/opt/homebrew/bin:/usr/bin:/bin`):
   exit 0, 3 min 1 s, after the pruning of `results/` and `data/`.
2. Products of `results/analysis` against `R/paper/pnas/analysis`:
   - byte-identical: class_orders.json/.txt, genome_counts.txt, meso_pools.json/.txt, misc_numbers.txt,
     pooled_designs.json (shipped, not regenerated), si_checks.txt, si_control.json, si_tables.txt, tab_rates.json/.txt,
     tilt_calib.npz, tilt_ml.npz, wall_model.txt/.err, win4.txt, windows.txt, windows_all.json/.txt.
   - parsed JSON, numerical differences only: genome_counts.json 4 of 120 values (largest absolute difference 1.4e-14,
     relative 2.7e-16); win4.json 369 of 2924 (3.7e-13, relative 1.7e-13); windows.json 65 of 635 (2.3e-13, relative
     1.8e-14). No key or non-numeric value differs. With `/usr/bin/python3` (numpy 1.26.4) windows.json came out
     byte-identical in an earlier run of this port, so the differences are last-digit rounding between numpy
     versions; that run was not repeated after the pruning. The count for genome_counts.json was 5 in an earlier run
     and 4 in the last one.
   - windows analysis: default source is the eight Deigo draws (`results/ratefit/out3`), as in the paper.
   - no original in `R/paper/pnas/analysis` to compare with (text outputs that the original project did not keep, or
     kept elsewhere): band_pairs.txt, burial_eq5.txt, burial_rate.txt, burial_split.tsv/.txt, fig3_pnas.txt,
     figS2.txt, figS3.txt, figS_counts.txt, figS_rate.txt, tilt_calib.txt, tilt_matched.txt, tilt_ml.txt.
3. `tables/tab_*.tex` against `R/paper/pnas/si_new/tab_*.tex`: all 9 byte-identical (tab_draws, tab_jack, tab_meso,
   tab_rates_windows, tab_tmrel, tab_wall, tab_windows, tab_winexcess, tab_winrates); no tab file of si_new is left
   without a generator.
4. Figures against the PDFs of the paper, `/opt/homebrew/bin/pdftoppm -r 60 -png`, fraction of differing pixels:
   0 of all pixels for each of the 13 figures (fig1_pnas, fig2_pnas, fig3_pnas, figS_counts, figS_strips, figS_rate,
   figS_windows, figS_checks, figS_tilt, figS1, figS2, figS3, figS4).
5. `grep -rnE "/Users/ssolo|/flash/|/saion_work/|/bucket/|/work/Szollosi" code`: no match outside
   `code/pipeline/config.sh` (after removing the `__pycache__` directories that a run leaves; the compiled files
   carry the absolute path of the checkout). Also checked: every file under `code/`, `run_all.sh` and
   `data/THIRD_PARTY.md` is ASCII; `bash -n` passes on every `.sh` and `.sbatch`; no file above 45 MB.

## Deviations

- Paths: scripts take locations from `code/paths.py` instead of positions relative to `paper/pnas`; table output goes
  to `tables/` instead of `si_new/`; docstring usage lines were reworded accordingly.
- `figS1.py` is `R/paper/fig1.py` renamed (its second output is the SI figure; the first, a figure of an earlier
  draft, is written to a temporary directory).
- `figS_rate.py` expects the pooled designs and the rf2 fits in one directory, as on the cluster; `run_all.sh` gives
  it a temporary directory of links to `results/ratefit/out2_deigo` and `out2_sims_fits`.
- `tilt_ml.py` is run with 2000 bootstrap replicates: that value, not the script default, reproduces the archived
  `tilt_ml.npz`.
- Pipeline launchers: `source "${THERMO_BITS_CONFIG:?...}"` added at the top; `#SBATCH -o` paths made relative to the
  submit directory; the quota guard is called only if `QUOTA_GUARD` is set; scripts are called as
  `$PIPELINE/<dir>/<script>`; the rate-fit Python reads its fixed inputs from `$THERMO_BITS_DATA`. In
  `08_plm_structure` the scripts of the original sub-directory `plm/` sit in the directory itself.
- Scripts on the inventory's dead list were ported where they back a number in the SI (geneaxis, gene_summ,
  gc_summ*, tb_summ, analyze_x3, robust_*, analyze_reg2, reg_fit2); `05_counts/summ_res.py` was added as the
  summariser behind tab:designs.
- `results/` holds more than the files `run_all.sh` reads: the outputs of `code/analysis`; `results/dnds/summary_*.txt`
  (source of the numbers typed into figS4.py and figS3.py); `results/plm/*summary*.txt`; and all of
  `results/ratefit/out2_sims_fits/fit_*` (read by `rf2_summ.py` for tab:rate). 204 files that nothing read were
  removed after an audit of the files opened during a full run.
- Not shipped: the genomes of the two Mac draws (`results/ratefit/out2_mac/draws`), so `WINDOWS_SRC=mac2` does not
  run; with the draws present in an earlier test it did not reproduce the archived two-draw `windows.json` either.

## Open problems

- `burial_eq5.py` gives 59,011 columns and 0.0302 (0.0195 to 0.0419); the SI text has 58,960 and 0.031 (0.020 to
  0.042). Not resolved (the local per-column files may not be those of the quoted run).
- `band_pairs.py`: the part that reads the replay directory is skipped; that directory is not local.
- Not ported: `render.py` and its template, `revision_numbers.txt`, `fig2_prep.py` (needs the third-party
  `bac120.tree.gz`; its three outputs are shipped in `data/figdata`).
- `pooled_designs.json` is shipped as archived; the script that wrote it was not found.
- Hand-typed tables (details in `provenance_map.tsv`): tab:sim and tab:axis reproduced from shipped run directories;
  tab:rate and five rows of tab:designs reproduced in point values, interval ends differ by up to 0.2 and 0.1; the
  other rows of tab:designs not traced; tab:hb found in the project log only (runs not local); tab:ratesim not
  traced.
- Writers not found in the project: `ogt.tsv`, `cov_dt.tsv` / `cov_dt2.tsv`, the KO score columns of
  `cov_life2.tsv`, the p_aerobe join (`cov_life3.tsv`), `ox/aer_train.npz`, `cov_dnds.tsv`, `chrono_tips.tsv`,
  `cogs_all.txt`, `lg.dat`, the command that wrote `bank64.npy`, `dnds/core_kos.txt`, `dnds/ribosomal_kos.txt`. Several
  launch command lines were not logged; each pipeline README says which.
- The pipeline scripts were ported, checked with `bash -n` and the path grep, and not run (no cluster access in
  this port). `02_ogt/predict.sbatch` (not part of this port) sources `$(dirname "$0")/../config.sh`, which does not
  resolve under sbatch, where the script runs from a spool copy.
- External code: `08_plm_structure/tokscore.sbatch` calls `$AFDB_TOK/code/prosst_fast.py`, a tokeniser from
  another project that is not in this repository.

## What a locally-run script still needs

Nothing outside the repository: `run_all.sh` ran from a clean shell with numpy, pandas, matplotlib and Biopython
only, and reads no third-party download. `Figure3_timetree.nwk` (Davin et al. 2025) is needed only for new rate fits
with `--time CHRONO` (`code/pipeline/07_ratefit`), which also need IQ-TREE.

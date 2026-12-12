#!/usr/bin/env bash
# Regenerates every product of code/analysis (results/analysis), every generated table (tables/) and every figure
# (figures/) from results/ and data/. No IQ-TREE. About two minutes on a laptop.
# usage: bash run_all.sh            (PYTHON=<interpreter> to use another python3; needs numpy, pandas, matplotlib, Bio)
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
export PYTHONWARNINGS=ignore MPLBACKEND=Agg
unset WINDOWS_SRC WINDOWS_JSON WINDOWS_ALL_JSON WIN4_JSON WIN4_CAT SI_OUT PANEL_LETTERS || true   # the paper uses the defaults (eight draws)
A=code/analysis; F=code/figures; O=results/analysis; RF=results/ratefit
mkdir -p $O tables figures
TMP=$(mktemp -d); trap 'rm -r "$TMP"' EXIT
step() { echo "== $*"; }

# ---- 1. analysis layer (order matters: windows.json first)
step windows;        $PY $A/windows.py       > $O/windows.txt          # -> windows.json  (reads pooled_designs.json)
step windows_all;    $PY $A/windows_all.py   > $O/windows_all.txt      # -> windows_all.json
step win4;           $PY $A/win4.py          > $O/win4.txt             # -> win4.json     (reads windows.json, two_draws/windows.json)
step genome_counts;  $PY $A/genome_counts.py > $O/genome_counts.txt    # -> genome_counts.json
step meso_pools;     $PY $A/meso_pools.py    > $O/meso_pools.txt       # -> meso_pools.json
step class_orders;   $PY $A/class_orders.py  > $O/class_orders.txt     # -> class_orders.json
step si_tables;      $PY $A/si_tables.py     > $O/si_tables.txt        # -> si_control.json, tables/tab_{windows,winexcess,winrates,tmrel,wall}.tex
step si_checks;      $PY $A/si_checks.py     > $O/si_checks.txt        # -> tables/tab_{draws,jack,meso}.tex
step tab_rates;      $PY $A/tab_rates.py     > $O/tab_rates.txt        # -> tab_rates.json, tables/tab_rates_windows.tex
step misc_numbers;   $PY $A/misc_numbers.py  > $O/misc_numbers.txt
step wall_model;     $PY $A/wall_model.py    > $O/wall_model.txt 2> $O/wall_model.err
step band_pairs;     $PY $A/band_pairs.py $RF/out2_pooled > $O/band_pairs.txt
step tilt_ml;        $PY $A/tilt_ml.py results/plm/accept_curves2.npz 2000 $O/tilt_ml.npz > $O/tilt_ml.txt
step tilt_calib;     $PY $A/tilt_calib.py results/plm/accept_curves2.npz 0.04 0.03,0.07 $O/tilt_calib.npz > $O/tilt_calib.txt
step tilt_matched;   $PY $A/tilt_matched.py results/plm/accept_curves2.npz > $O/tilt_matched.txt
step burial_split;   $PY $A/burial_split.py $O/burial_split.tsv > $O/burial_split.txt
step burial_rate;    $PY $A/burial_rate.py "$RF/out2_sims_fits/fit_LG_RED_tm_cols_s*/part_*.tsv.cols.tsv" data/structure/burial.tsv.gz > $O/burial_rate.txt
step burial_eq5;     $PY $A/burial_eq5.py "$RF/out2_sims_fits/fit_LG_RED_tm_colsv_s*/part_*.tsv.cols.tsv" data/structure/burial.tsv.gz > $O/burial_eq5.txt
# summaries of the pipeline runs behind SI Tables S1 to S5 and S15 (the scripts of code/pipeline, on the stored tables)
P5=code/pipeline/05_counts; P7=code/pipeline/07_ratefit; SX=$RF/out2_sims_extra
step ladder_summ;    $PY $P5/ladder_summ.py results/counts/ladder > $O/ladder_summ.txt                      # Table S1, corrected estimator
step summ_res;       $PY $P5/summ_res.py $(find results/counts -name 'res_*.tsv' -not -path '*/ladder/*' | LC_ALL=C sort) > $O/summ_res.txt   # Table S1 and the contrasts of SI Secs. S2 and S8, one row per table
step rf2_summ;       $PY $P7/rf2_summ.py $RF/out2_sims_fits > $O/rf2_summ.txt                               # Tables S2, S3
step simiq_summ;     $PY $P7/simiq_summ.py $SX/simiq_s33001 > $O/simiq_summ.txt                             # simulations with free branch lengths
step axis_summ;      $PY $P7/axis_summ.py $RF/out2_pooled 7101,8101,9101 axisR_s > $O/axis_summ_main.txt    # Table S4
                     $PY $P7/axis_summ.py $RF/out2_pooled 7001,8001,9001 axis_s  > $O/axis_summ_dated.txt
step hb_summ;        $PY $P7/hb_summ.py $SX/hbsim_e0.04_s31001 $SX/hbsim_e0.15_s32001 $SX/hbsimiq_e0.04_s41001 $SX/hbsimiq_e0.04_s41002 > $O/hb_summ.txt   # Table S5
step rate_sim_summ;  $PY $P7/rate_sim_summ.py $SX/ratesim_s81001 > $O/rate_sim_summ.txt                     # Table S15

# ---- 2. figures
# figS_rate.py reads the pooled designs (out2_pooled) and the rf2 fits and simulations (out2_sims_fits) from one
# directory, as in the pipeline (ratefit/out2): a temporary directory of links stands in for it.
ln -s "$PWD"/$RF/out2_pooled/* "$PWD"/$RF/out2_sims_fits/* "$TMP"/
step "Fig. 1";            $PY $F/fig1_pnas.py figures/fig1_pnas
step "Fig. 2";            $PY $F/fig2_pnas.py figures/fig2_pnas
step "Fig. 3";            $PY $F/fig3_pnas.py $RF/out2_pooled figures/fig3_pnas > $O/fig3_pnas.txt
step "SI fig:counts";     $PY $F/figS_counts.py results/counts figures/figS_counts > $O/figS_counts.txt
step "SI fig:strips";     $PY $F/figS_strips.py results/counts figures/figS_strips
step "SI fig:allest";     $PY $F/figS_rate.py "$TMP" figures/figS_rate > $O/figS_rate.txt
step "SI fig:windows";    $PY $F/figS_windows.py figures/figS_windows
step "SI fig:checks";     $PY $F/figS_checks.py figures/figS_checks
step "SI fig:S1";         $PY $F/figS1.py figures/figS1
step "SI fig:dnds";       $PY $F/figS4.py figures/figS4
step "SI fig:tilt";       $PY $F/figS_tilt.py figures/figS_tilt
step "SI fig:meso";       $PY $F/figS2.py results/counts figures/figS2 > $O/figS2.txt
step "SI fig:cross";      $PY $F/figS3.py results/counts figures/figS3 > $O/figS3.txt

# ---- 3. context file for Claude Code (CLAUDE.md), from the maps, this script and the notebook sections
step "CLAUDE.md";         $PY docs/build_context.py
echo "done: results/analysis, tables/, figures/"

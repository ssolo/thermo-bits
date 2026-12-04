#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# robustness runs of ratefit v2 on Deigo (short and compute in parallel); banks first, dependent runs after them
set -u
cd $THERMO_WORK/ratefit
X="--exclude=deigo011901,deigo011905,deigo011912,deigo011927,deigo011910"
shuf --random-source=<(yes) cogs_all.txt | head -150 > cogs_sim3.txt
b32=$(sbatch --parsable -p short -t 2:00:00 -c 4 --mem=32G -J rf_bank32 -o logs/bank32_%j.txt $X --wrap "module load python/3.11.4; python3 $PIPELINE/07_ratefit/bank.py ../pred/fam_Bacteria/aln 32 bank32.npy")
b128=$(sbatch --parsable -p short -t 2:00:00 -c 4 --mem=48G -J rf_bank128 -o logs/bank128_%j.txt $X --wrap "module load python/3.11.4; python3 $PIPELINE/07_ratefit/bank.py ../pred/fam_Bacteria/aln 128 bank128.npy")
bm=$(sbatch --parsable -p short -t 2:00:00 -c 4 --mem=32G -J rf_bankM -o logs/bankM_%j.txt $X --wrap "module load python/3.11.4; python3 $PIPELINE/07_ratefit/bank.py ../pred/fam_Bacteria/aln 64 bank64_meso.npy 200000 M")
N=216   # 866 families, 4 per task -> tasks 0..216
run() { # name partition outdir mode per list dep options...
  local name=$1 part=$2 out=$3 mode=$4 per=$5 list=$6 dep=$7; shift 7
  local n=$(( ($(wc -l < $list) + per - 1) / per - 1 ))
  local d=""; [ -n "$dep" ] && d="--dependency=afterok:$dep"
  sbatch --parsable -p $part --array=0-$n -J $name $d $PIPELINE/07_ratefit/rf2.sbatch $mode $out $list $per "$@"
}
echo fit_lg_red_tm   $(run f_lgRtm  short   out2/fit_LG_RED_tm      fit 4 cogs_all.txt "" --exch LG --time RED --classes tm)
echo fit_lg_chr_tm   $(run f_lgCtm  compute out2/fit_LG_CHRONO_tm   fit 4 cogs_all.txt "" --exch LG --time CHRONO --classes tm)
echo fit_lg_red_mm   $(run f_lgRmm  short   out2/fit_LG_RED_mm      fit 4 cogs_all.txt "" --exch LG --time RED --classes mm)
echo fit_lg_chr_mm   $(run f_lgCmm  compute out2/fit_LG_CHRONO_mm   fit 4 cogs_all.txt "" --exch LG --time CHRONO --classes mm)
echo fit_f81_chr_tm  $(run f_f8Ctm  short   out2/fit_F81_CHRONO_tm  fit 4 cogs_all.txt "" --exch F81 --time CHRONO --classes tm)
echo fit_lg_red_s2   $(run f_lgRs2  compute out2/fit_LG_RED_tm_seed2 fit 4 cogs_all.txt "" --exch LG --time RED --classes tm --seed 1000)
echo fit_lg_red_K32  $(run f_K32    short   out2/fit_LG_RED_tm_K32  fit 4 cogs_all.txt $b32 --exch LG --time RED --classes tm --bank bank32.npy)
echo fit_lg_red_K128 $(run f_K128   compute out2/fit_LG_RED_tm_K128 fit 4 cogs_all.txt $b128 --exch LG --time RED --classes tm --bank bank128.npy)
echo fit_lg_red_mesobank $(run f_bM short  out2/fit_LG_RED_tm_mesobank fit 4 cogs_all.txt $bm --exch LG --time RED --classes tm --bank bank64_meso.npy)
echo sim_lg_red      $(run s_lgR    short   out2/sim_LG_RED         sim 1 cogs_sim3.txt "" --exch LG --time RED --classes tm)
echo sim_lg_red_clock $(run s_lgRc  compute out2/sim_LG_RED_clock03 sim 1 cogs_sim3.txt "" --exch LG --time RED --classes tm --clock 0.3)
echo sim_lg_red_off  $(run s_lgRo   short   out2/sim_LG_RED_offbank50 sim 1 cogs_sim3.txt "" --exch LG --time RED --classes tm --offbank 50)
echo sim_lg_chr      $(run s_lgC    compute out2/sim_LG_CHRONO      sim 1 cogs_sim3.txt "" --exch LG --time CHRONO --classes tm)

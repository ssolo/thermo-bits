#!/bin/bash
source "${THERMO_BITS_CONFIG:?source code/pipeline/config.sh before submitting}"
# The four analyses of 3 Dec 2026 on the windows of growth temperature (Deigo). Submits arrays of run3.sbatch only:
# nothing is deleted and nothing is cancelled. A run directory that is already in out3/launch_ids.txt is skipped,
# so a set that was submitted in part (limit on submitted jobs) can be submitted again without duplicates.
# usage: bash launch_win4.sh <set> [partition, default compute]      sets:
#   n14       five windows, four orders per phylum, at most 14 genomes per class, IQ-TREE 3.0.1, draws 71001 to 74001
#   hot       >= 70 C, {2, 4} orders per phylum x IQ-TREE {2.3.6, 3.0.1}, draws 71001 to 78001 (the same seed gives the
#             same sample to both versions; four orders, 3.0.1, 71001 and 72001 repeat the run on the Mac)
#   v2        the four cooler windows as on the Mac (four orders, at most 32, draws 71001 and 72001) with IQ-TREE 2.3.6
#   w32       the four cooler windows as on the Mac (four orders, at most 32 genomes per class) with IQ-TREE 3.0.1, draws
#             71001 to 78001 (71001 and 72001 repeat the run on the Mac; with hot, four orders, 3.0.1: eight draws of all five)
#   jack      jackknife over phyla, five windows as on the Mac (four orders, at most 32, draws 71001 and 72001), 3.0.1
#   meso      mesophiles of 33 to 38 C against mesophiles of 20 to 27 C, four orders, 3.0.1, draws 71001 to 78001
#   mesofree  the same from genomes annotated as free-living (host_any = 0 in rate_cov.tsv)
#   mesobal   as meso, with the same numbers of orders per phylum and of genomes per order in the two classes (--balance)
#   mesomatch as mesobal, of 256 draws of a family the one in which the two classes span the most similar RED (--match 256)
# environment: PER (families per chunk; PER50 ... PER70 for jack), PAR=w with CHUNKS=m (run3p.sbatch: m chunks per task,
#   w of them side by side on w cores), SEEDS and WINS (restrict the draws and the windows), T (time limit), DRY=1 (print
#   the sbatch commands only), FORCE=1 (submit a run directory again: keep its PER). The job ids are appended to
#   out3/launch_ids.txt.
# ASCII only.
set -euo pipefail
cd $THERMO_WORK/ratefit
if [ -n "${QUOTA_GUARD:-}" ]; then source "$QUOTA_GUARD"; qg_require || exit 93; fi
SET=$1; P=${2:-compute}; T=${T:-6:00:00}; L=cogs_all.txt; N=$(wc -l < $L); mkdir -p out3 logs
sub() {          # sub <job name> <axis|jack> <IQ-TREE 2|3> <out dir> <families per task> <options ...>
  local name=$1 what=$2 v=$3 out=$4 per=$5; shift 5
  if [ "${FORCE:-0}" != 1 ] && grep -q " $out " out3/launch_ids.txt 2>/dev/null; then echo "skip $out (in out3/launch_ids.txt)"; return 0; fi
  local nc=$(( (N + per - 1) / per )); local n=$(( nc - 1 )); local sb=$PIPELINE/07_ratefit/run3.sbatch; local res=""; local w=${PAR:-1}; local m=${CHUNKS:-$w}
  if [ $w -gt 1 ]; then                                    # run3p.sbatch: m chunks per task, w of them side by side on w cores
    n=$(( (nc + m - 1) / m - 1 )); sb=$PIPELINE/07_ratefit/run3p.sbatch; res="-c $w --mem=$((3 * w / 2))G --export=ALL,CHUNKS=$m"; fi
  if [ "${DRY:-0}" = 1 ]; then echo "DRY: sbatch -p $P -t $T $res --array=0-$n -J $name $sb $what $v $out $L $per $*"; return 0; fi
  local id; id=$(sbatch --parsable -p $P -t $T $res --array=0-$n -J $name $sb $what $v $out $L $per "$@")
  echo "$id $name $P $out tasks=$((n + 1)) per=$per $sb par=$w chunks=$m : $what v$v $*" | tee -a out3/launch_ids.txt
}
WIN=${WINS:-"50_55 55_60 60_65 65_70 70_200"}; S2="71001 72001"; S4="71001 72001 73001 74001"; S8="$S4 75001 76001 77001 78001"
if [ -n "${SEEDS:-}" ]; then S2=$SEEDS; S4=$SEEDS; S8=$SEEDS; fi                    # SEEDS and WINS restrict a set (to submit it in parts)
case $SET in
  n14) for s in $S4; do for b in $WIN; do
         sub n14_${b%_*} axis 3 out3/n14_s${s}_t$b ${PER:-24} --seed $s --orders_per 4 --nmax 14 --tlo ${b%_*} --thi ${b#*_}; done; done;;
  hot) for s in $S8; do for o in 2 4; do for v in 2 3; do
         sub hot_o${o}v$v axis $v out3/hot_o${o}_v${v}_s$s ${PER:-48} --seed $s --orders_per $o --tlo 70 --thi 200; done; done; done;;
  v2)  for s in $S2; do for b in 50_55 55_60 60_65 65_70; do
         sub v2_${b%_*} axis 2 out3/win_v2_s${s}_t$b ${PER:-12} --seed $s --orders_per 4 --tlo ${b%_*} --thi ${b#*_}; done; done;;
  w32) for s in $S8; do for b in ${WINS:-"50_55 55_60 60_65 65_70"}; do
         sub w32_${b%_*} axis 3 out3/w32_s${s}_t$b ${PER:-4} --seed $s --orders_per 4 --tlo ${b%_*} --thi ${b#*_}; done; done;;
  jack) for s in $S2; do for b in $WIN; do
         case $b in 50_55) per=${PER50:-1};; 55_60) per=${PER55:-1};; 60_65) per=${PER60:-2};; 65_70) per=${PER65:-3};; *) per=${PER70:-10};; esac
         sub jk_${b%_*} jack 3 out3/jack_s${s}_t$b $per --seed $s --orders_per 4 --tlo ${b%_*} --thi ${b#*_}; done; done;;
  meso) for s in $S8; do
         sub meso axis 3 out3/meso_s$s ${PER:-12} --seed $s --orders_per 4 --tlo 33 --thi 38 --mlo 20 --mhi 27; done;;
  mesofree) for s in $S8; do
         sub mesofree axis 3 out3/mesofree_s$s ${PER:-12} --seed $s --orders_per 4 --tlo 33 --thi 38 --mlo 20 --mhi 27 --allow 0,1000,free; done;;
  mesobal) for s in $S8; do
         sub mesobal axis 3 out3/mesobal_s$s ${PER:-12} --seed $s --orders_per 4 --tlo 33 --thi 38 --mlo 20 --mhi 27 --balance; done;;
  mesomatch) for s in $S8; do
         sub mesomatch axis 3 out3/mesomatch_s$s ${PER:-12} --seed $s --orders_per 4 --tlo 33 --thi 38 --mlo 20 --mhi 27 --balance --match 256; done;;
  *) echo "set: n14 | hot | v2 | w32 | jack | meso | mesofree | mesobal | mesomatch"; exit 2;;
esac

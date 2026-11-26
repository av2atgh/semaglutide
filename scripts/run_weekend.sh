#!/bin/bash
# Unattended two-day run. Every stage is resumable (it skips when its output
# exists), every shard failure is retried once and then skipped, and no failure
# halts the run: the point is to use the whole window, not to stop at the first
# bad ligand.
#
#   nohup scripts/run_weekend.sh > results/logs/weekend.log 2>&1 &
#
# Stages, in order; pass stage names to run a subset:
#   tier1_B    pharmacophore/Morgan similarity over the whole library
#   calib_B    calibrate assay B on measured ChEMBL actives + matched decoys
#   tier2_B    align the tier-1 survivors onto the orforglipron pose
#   screen_B   dock the tier-2 survivors into 6XOX, score vs the reference
#   sample_A1  chemotype-stratified sample for the peptide subsite
#   tier2_A1   align that sample onto the semaglutide 7-12 segment
#   screen_A1  dock the survivors into the A1 subsite of 7KI0
#   confirm    re-dock the leaders in the second structure of each site
#   select     counter-screen the leaders against GCGR, GIPR, GLP-2R
#   statepref  dock leads and measured labels into active vs inactive states
#   calib_A1   calibrate the A1 subsite, which the original run never did
#   ensemble_B re-rank site B over the active-state structures where
#              the orforglipron pocket is open
#   aglycone_B screen the deglycosylated library the window never saw
#
# source_B (the source-directed screen) is defined below but not in the
# default list; it is driven from the hits' own organisms, so it only means
# anything after screen_B.

set -u
cd "$(dirname "$0")/.."
ROOT=$(pwd)
PY=${PY:-python3}
# stdout to a log file is block-buffered, which hides every progress line
# until a stage ends; unattended runs are only watchable if they flush.
export PYTHONUNBUFFERED=1
# This machine is an M2 Pro: 6 performance + 4 efficiency cores. Measured
# throughput (scripts/16_bench_workers.py, exhaustiveness 8):
#
#   1 worker x 2 threads, nice   3.04 lig/min   silent
#   2 workers x 2 threads, nice  6.08 lig/min   silent   <- the setting
#   3 workers x 2 threads        8.10 lig/min   audible
#   4 workers x 2 threads        9.15 lig/min   fan at full
#
# Two workers scale perfectly and nice costs nothing at that width, because
# `nice` on Apple silicon means background QoS, i.e. the efficiency cores. Past
# two workers the gain per degree of heat collapses, so the run stays at two,
# and every stage waits for the load average to fall below LOAD_MAX first.
#
# Those rates were measured on 400-560 Da controls and do not transfer: the
# ChEMBL actives reach 900 Da and 14 rotatable bonds, and at exhaustiveness 16
# they cost ~4 min each, 12x the benchmark. Docking time grows with the search
# space, not with the compound count, so exhaustiveness stays at 8 (the value
# the self-docking validation was done at, 1.9-2.1 A) and the calibration draws
# 3 decoys per active rather than 10. Both are chosen so the calibration AUC
# lands in hours and the screens still fit the window.
SHARDS=${SHARDS:-2}
CPU=${CPU:-2}
NICE=${NICE:-"nice -n 15"}
LOAD_MAX=${LOAD_MAX:-6.0}
LOAD_WAIT=${LOAD_WAIT:-60}
LOAD_TRIES=${LOAD_TRIES:-120}
EXH=${EXH:-8}
LOGS=$ROOT/results/logs
SCRATCH=${SCRATCH:-$ROOT/results/tmp}
mkdir -p "$LOGS" "$SCRATCH"

TIER1_KEEP=${TIER1_KEEP:-8000}
TIER2_KEEP_B=${TIER2_KEEP_B:-1200}
STRAT_N=${STRAT_N:-20000}
TIER2_KEEP_A1=${TIER2_KEEP_A1:-1200}
POOL_LIMIT=${POOL_LIMIT:-150000}
N_PER_ACTIVE=${N_PER_ACTIVE:-3}
TOP_CONFIRM=${TOP_CONFIRM:-25}
SOURCE_KEEP=${SOURCE_KEEP:-500}

say() { echo "[$(date '+%F %T')] $*"; }

wait_for_load() {  # hold off while someone else is using the machine
  local i=0
  while [ "$i" -lt "$LOAD_TRIES" ]; do
    local l
    l=$(uptime | sed -E 's/.*load averages?: *//' | awk '{print $1}' | tr -d ,)
    if awk -v a="$l" -v b="$LOAD_MAX" 'BEGIN{exit !(a<b)}'; then
      [ "$i" -gt 0 ] && say "load $l < $LOAD_MAX, resuming"
      return 0
    fi
    [ "$i" = 0 ] && say "load $l >= $LOAD_MAX, waiting"
    sleep "$LOAD_WAIT"
    i=$((i+1))
  done
  say "load still high after $((LOAD_TRIES*LOAD_WAIT))s, going ahead anyway"
}

run() {  # run <logname> <cmd...>; retry once, never abort the script
  local name=$1; shift
  say "START $name"
  if $NICE "$@" >>"$LOGS/$name.log" 2>&1; then
    say "OK    $name"
    return 0
  fi
  say "RETRY $name"
  if $NICE "$@" >>"$LOGS/$name.log" 2>&1; then
    say "OK    $name (on retry)"
    return 0
  fi
  say "FAIL  $name -- continuing (see $LOGS/$name.log)"
  return 1
}

parallel_shards() {  # parallel_shards <logprefix> <cmd template with {S}>
  local name=$1; shift
  wait_for_load
  local pids=()
  for i in $(seq 0 $((SHARDS-1))); do
    # shards build the same reference files in the same directory, so a
    # simultaneous start lets one read the other's half-written PDB; stagger
    # them past that setup instead of relying on the retry
    [ "$i" -gt 0 ] && sleep 20
    local cmd=()
    for arg in "$@"; do cmd+=("${arg//\{S\}/$i/$SHARDS}"); done
    ( run "${name}_$i" "${cmd[@]}" ) &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p"; done
  say "shards done: $name"
}

head_csv() {  # head_csv <in> <out> <n>
  $PY -I -c "
import pandas as pd, sys
pd.read_csv(sys.argv[1]).head(int(sys.argv[3])).to_csv(sys.argv[2], index=False)
print('wrote', sys.argv[2])" "$1" "$2" "$3"
}

merge_tier2() {  # merge_tier2 <dir> <keep>
  $PY -I -c "
import glob, pandas as pd, sys
d, keep = sys.argv[1], int(sys.argv[2])
fs = sorted(glob.glob(d + '/tier2_*-of-*.csv'))
if not fs:
    raise SystemExit('no tier2 shards in ' + d)
df = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
df = df.drop_duplicates(subset='name').sort_values('align_score', ascending=False)
df.head(keep).to_csv(d + '/tier2.csv', index=False)
print(len(fs), 'shards,', len(df), 'aligned ->', min(keep, len(df)), 'kept')" "$1" "$2"
}

stage_tier1_B() {
  local d=data/libraries/prefilter_coconut_B
  [ -f $d/tier1.csv ] && { say "skip tier1_B"; return; }
  wait_for_load
  run tier1_B $PY -I scripts/12_prefilter.py --target 6XOX --second-ref 6X1A \
    --library data/libraries/coconut_screen.csv --tag coconut_B \
    --tier1-keep "$TIER1_KEEP" --tier1-only
}

stage_calib_B() {
  [ -f results/calibration/calib_B/scores.csv ] && { say "skip calib_B"; return; }
  parallel_shards calib_B $PY -I scripts/05_calibrate.py --target 6XOX \
    --labelled data/ligands/chembl_glp1r.csv --pool data/libraries/coconut_screen.csv \
    --n-active 50 --n-inactive 50 --n-per-active "$N_PER_ACTIVE" --tag calib_B \
    --pool-limit "$POOL_LIMIT" \
    --exhaustiveness "$EXH" --cpu "$CPU" --shard '{S}'
  run calib_B_merge $PY -I scripts/15_merge.py \
    --dirs "results/calibration/calib_B_*-of-$SHARDS" --out results/calibration/calib_B
}

stage_tier2_B() {
  local d=data/libraries/prefilter_coconut_B
  [ -f $d/tier2.csv ] && { say "skip tier2_B"; return; }
  [ -f $d/tier1.csv ] || { say "tier2_B needs $d/tier1.csv (tier 1 run)"; return; }
  parallel_shards tier2_B $PY -I scripts/12_prefilter.py --target 6XOX \
    --second-ref 6X1A --library data/libraries/coconut_screen.csv --tag coconut_B \
    --skip-tier1 --tier1-keep "$TIER1_KEEP" --tier2-keep 100000 --shard '{S}'
  merge_tier2 $d "$TIER2_KEEP_B"
}

stage_screen_B() {
  local d=data/libraries/prefilter_coconut_B
  [ -f results/screen/coconut_B/scores.csv ] && { say "skip screen_B"; return; }
  [ -f $d/tier2.csv ] || { say "screen_B needs $d/tier2.csv"; return; }
  parallel_shards screen_B $PY -I scripts/04_screen.py --target 6XOX \
    --library $d/tier2.csv --tag coconut_B --exhaustiveness "$EXH" --cpu "$CPU" \
    --nofilter --drop-poses --shard '{S}'
  run screen_B_merge $PY -I scripts/15_merge.py \
    --dirs "results/screen/coconut_B_*-of-$SHARDS" --out results/screen/coconut_B
}

stage_sample_A1() {
  [ -f data/libraries/coconut_strat.csv ] && { say "skip sample_A1"; return; }
  run sample_A1 $PY -I scripts/14_stratified_sample.py --n "$STRAT_N"
}

stage_tier2_A1() {
  local d=data/libraries/prefilter_coconut_A1
  [ -f $d/tier2.csv ] && { say "skip tier2_A1"; return; }
  parallel_shards tier2_A1 $PY -I scripts/12_prefilter.py --target 7KI0 \
    --subsite A1 --library data/libraries/coconut_strat.csv --tag coconut_A1 \
    --tier2-keep 100000 --shard '{S}'
  merge_tier2 $d "$TIER2_KEEP_A1"
}

stage_screen_A1() {
  local d=data/libraries/prefilter_coconut_A1
  [ -f results/screen/coconut_A1/scores.csv ] && { say "skip screen_A1"; return; }
  [ -f $d/tier2.csv ] || { say "screen_A1 needs $d/tier2.csv"; return; }
  parallel_shards screen_A1 $PY -I scripts/04_screen.py --target 7KI0 --subsite A1 \
    --library $d/tier2.csv --tag coconut_A1 --exhaustiveness "$EXH" --cpu "$CPU" \
    --nofilter --drop-poses --shard '{S}'
  run screen_A1_merge $PY -I scripts/15_merge.py \
    --dirs "results/screen/coconut_A1_*-of-$SHARDS" --out results/screen/coconut_A1
}

stage_source_B() {
  # hits -> source organisms -> everything those organisms make -> screen again.
  # The main window removes lipophilic donor-rich polyphenols, which is most of
  # what these genera make; it threw out both canonical Morus adducts, one of
  # them by 0.10 of a log unit. Here the window is relaxed for the organisms
  # the screen itself nominated, rather than for all 738k compounds.
  local d=data/libraries/prefilter_source_B
  [ -f results/screen/source_B/scores.csv ] && { say "skip source_B"; return 0; }
  [ -f data/libraries/source_screen.csv ] || {
    say "source_B needs data/libraries/source_screen.csv (run 17_build_source_set.py)"
    return 0; }
  if [ ! -f $d/tier2.csv ]; then
    parallel_shards tier2_source_B $PY -I scripts/12_prefilter.py --target 6XOX \
      --second-ref 6X1A --library data/libraries/source_screen.csv --tag source_B \
      --tier1-keep 2000 --tier2-keep 100000 --shard '{S}'
    merge_tier2 $d "$SOURCE_KEEP"
  fi
  [ -f $d/tier2.csv ] || { say "source_B: tier 2 produced nothing"; return 0; }
  parallel_shards screen_source_B $PY -I scripts/04_screen.py --target 6XOX \
    --library $d/tier2.csv --tag source_B --exhaustiveness "$EXH" --cpu "$CPU" \
    --nofilter --drop-poses --shard '{S}'
  run source_B_merge $PY -I scripts/15_merge.py \
    --dirs "results/screen/source_B_*-of-$SHARDS" --out results/screen/source_B
}

stage_confirm() {
  # a lead must behave in a second, independent structure of the same site
  if [ -f results/screen/coconut_B/scores.csv ] && \
     [ ! -f results/screen/confirm_B_6X1A/scores.csv ]; then
    # the raw ranking is nearly half synthetic, so confirm the natural-product
    # list when it exists: the question asked is about natural compounds
    src=results/screen/coconut_B/leads_nplike.csv
    [ -f "$src" ] || src=results/screen/coconut_B/scores.csv
    head_csv "$src" "$SCRATCH/lead_B.csv" "$TOP_CONFIRM"
    run confirm_B_6X1A $PY -I scripts/04_screen.py --target 6X1A \
      --library "$SCRATCH/lead_B.csv" --tag confirm_B_6X1A --exhaustiveness 16 \
      --num-modes 9 --cpu "$CPU" --nofilter
  fi
  if [ -f results/screen/coconut_A1/scores.csv ] && \
     [ ! -f results/screen/confirm_A1_6X18/scores.csv ]; then
    head_csv results/screen/coconut_A1/scores.csv "$SCRATCH/lead_A1.csv" "$TOP_CONFIRM"
    run confirm_A1_6X18 $PY -I scripts/04_screen.py --target 6X18 --subsite A1 \
      --library "$SCRATCH/lead_A1.csv" --tag confirm_A1_6X18 --exhaustiveness 16 \
      --num-modes 9 --cpu "$CPU" --nofilter
  fi
}

stage_calib_A1() {
  # the A1 screen was never calibrated: there is no calib_A1 in the original
  # stage list, so no A1 lead table was ever published. Same labels and the
  # same decoy construction as calib_B, at the 512 A^2 peptide 7-12 subsite.
  # The result is a method result as much as a site result: whether the assay
  # generalises from a 737 A^2 lipophilic pocket to a small polar subsite.
  [ -f results/calibration/calib_A1/scores.csv ] && { say "skip calib_A1"; return; }
  parallel_shards calib_A1 $PY -I scripts/05_calibrate.py --target 7KI0 \
    --subsite A1 --labelled data/ligands/chembl_glp1r.csv \
    --pool data/libraries/coconut_screen.csv \
    --n-active 50 --n-inactive 50 --n-per-active "$N_PER_ACTIVE" --tag calib_A1 \
    --pool-limit "$POOL_LIMIT" --exhaustiveness "$EXH" --cpu "$CPU" --shard '{S}'
  run calib_A1_merge $PY -I scripts/15_merge.py \
    --dirs "results/calibration/calib_A1_*-of-$SHARDS" --out results/calibration/calib_A1
}

stage_ensemble_B() {
  # caveat 5: the site B ranking is specific to the 6XOX conformation. Re-dock
  # the whole screened set into two more active-state structures and rank on
  # the aggregate. --pad 7 on 6X1A because its own ligand is smaller than
  # orforglipron and the default box clipped the heavier leads.
  local d=data/libraries/prefilter_coconut_B
  [ -f $d/tier2.csv ] || { say "ensemble_B needs $d/tier2.csv"; return; }
  if [ ! -f results/screen/ens_B_6X1A/scores.csv ]; then
    parallel_shards ens_B_6X1A $PY -I scripts/04_screen.py --target 6X1A \
      --library $d/tier2.csv --tag ens_B_6X1A --exhaustiveness "$EXH" \
      --cpu "$CPU" --pad 7 --nofilter --drop-poses --shard '{S}'
    run ens_B_6X1A_merge $PY -I scripts/15_merge.py \
      --dirs "results/screen/ens_B_6X1A_*-of-$SHARDS" --out results/screen/ens_B_6X1A
  fi
  if [ ! -f results/screen/ens_B_6X18/scores.csv ]; then
    parallel_shards ens_B_6X18 $PY -I scripts/04_screen.py --target 6X18 \
      --library $d/tier2.csv --tag ens_B_6X18 --exhaustiveness "$EXH" \
      --cpu "$CPU" --pad 7 --nofilter --drop-poses --shard '{S}'
    run ens_B_6X18_merge $PY -I scripts/15_merge.py \
      --dirs "results/screen/ens_B_6X18_*-of-$SHARDS" --out results/screen/ens_B_6X18
  fi
  run ensemble_B_combine $PY -I scripts/08_ensemble.py --tag ens_B
}

stage_statepref() {
  # caveat 1: docking is not agonism. Dock the leads and measured agonist /
  # inverse-agonist labels into active and inactive conformations and keep the
  # difference only if it discriminates.
  [ -f results/statepref/statepref/statepref.csv ] && { say "skip statepref"; return; }
  parallel_shards statepref $PY -I scripts/07_statepref.py --tag statepref \
    --exhaustiveness "$EXH" --cpu "$CPU" --shard '{S}'
}

stage_aglycone_B() {
  # The screen never saw a glycoside: the dockable window removed all of them,
  # so np_classifier_is_glycoside is False for all 381,232 rows of
  # coconut_screen.csv. In an organism the glycoside is often the storage form
  # and what reaches a receptor is the aglycone, so the scaffolds underneath an
  # abundant chemotype were never screened. 19_build_aglycone_set.py cleaves
  # them; this runs the same funnel over the result.
  local d=data/libraries/prefilter_aglycone_B
  local lib=data/libraries/aglycone_screen.csv
  [ -f $lib ] || { say "aglycone_B needs $lib (run 19_build_aglycone_set.py)"; return; }
  if [ ! -f $d/tier1.csv ]; then
    wait_for_load
    run aglycone_tier1 $PY -I scripts/12_prefilter.py --target 6XOX \
      --second-ref 6X1A --library $lib --tag aglycone_B \
      --tier1-keep "$TIER1_KEEP" --tier1-only
  fi
  if [ ! -f $d/tier2.csv ]; then
    [ -f $d/tier1.csv ] || { say "aglycone_B tier 1 produced nothing"; return; }
    parallel_shards aglycone_tier2 $PY -I scripts/12_prefilter.py --target 6XOX \
      --second-ref 6X1A --library $lib --tag aglycone_B \
      --skip-tier1 --tier1-keep "$TIER1_KEEP" --tier2-keep 100000 --shard '{S}'
    merge_tier2 $d "$TIER2_KEEP_B"
  fi
  if [ ! -f results/screen/aglycone_B/scores.csv ]; then
    [ -f $d/tier2.csv ] || { say "aglycone_B needs $d/tier2.csv"; return; }
    parallel_shards aglycone_screen $PY -I scripts/04_screen.py --target 6XOX \
      --library $d/tier2.csv --tag aglycone_B --exhaustiveness "$EXH" \
      --cpu "$CPU" --nofilter --drop-poses --shard '{S}'
    run aglycone_screen_merge $PY -I scripts/15_merge.py \
      --dirs "results/screen/aglycone_B_*-of-$SHARDS" --out results/screen/aglycone_B
  fi
}

stage_select() {
  [ -f results/screen/coconut_B/scores.csv ] && [ ! -d results/selectivity/sel_B ] && \
    run select_B $PY -I scripts/06_selectivity.py --from results/screen/coconut_B --scores leads_nplike.csv \
      --top "$TOP_CONFIRM" --tag sel_B --exhaustiveness "$EXH" --cpu "$CPU"
  [ -f results/screen/coconut_A1/scores.csv ] && [ ! -d results/selectivity/sel_A1 ] && \
    run select_A1 $PY -I scripts/06_selectivity.py --from results/screen/coconut_A1 \
      --top "$TOP_CONFIRM" --tag sel_A1 --exhaustiveness "$EXH" --cpu "$CPU"
  return 0
}

STAGES=${*:-"tier1_B calib_B tier2_B screen_B sample_A1 tier2_A1 screen_A1 source_B confirm select statepref calib_A1 ensemble_B aglycone_B"}
say "weekend run: stages [$STAGES], $SHARDS shards x $CPU cpu ($NICE), "\
    "exhaustiveness $EXH, pausing whenever load >= $LOAD_MAX"
for s in $STAGES; do
  "stage_$s"
done
say "weekend run finished"

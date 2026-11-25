#!/bin/bash
# Tonight's chain, Wednesday 25 November.
#
# statepref is already running as two shards, with the second suspended by the
# governor until 21:00. This waits for both to exit and then runs the night's
# two stages in the order the plan sets: calib_A1 first because it is short and
# settles whether the assay generalises to a polar subsite, then the site B
# ensemble, which is the long one and the remedy for caveat 5.
#
# Worker count is not managed here. scripts/governor.sh owns it and holds the
# machine to one worker until 21:00, suspending the second shard of whatever
# sharded stage is running. This script only decides what runs next, never how
# many cores it gets.
#
#   nohup scripts/queue_night_1125.sh > results/logs/queue_night_1125.log 2>&1 &

set -u
cd "$(dirname "$0")/.."
say() { echo "[$(date '+%F %T')] $*"; }

say "waiting for statepref shards to finish"
while pgrep -f '07_statepref.py' > /dev/null; do sleep 60; done
say "statepref shards gone"

# merge the two shards' tables and report the calibration over the full set
if [ -d results/statepref/statepref_0-of-2 ]; then
  say "merging statepref shards"
  python3 -I scripts/18_statepref_report.py --dirs 'results/statepref/statepref_*-of-2' \
      --out results/statepref/statepref || say "FAIL statepref merge -- continuing"
fi

for stage in calib_A1 ensemble_B; do
  say "START $stage"
  if scripts/run_weekend.sh "$stage"; then
    say "DONE $stage"
  else
    say "FAIL $stage -- continuing"
  fi
done
say "night chain complete"

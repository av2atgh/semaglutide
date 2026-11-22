#!/bin/bash
# Hold the run to the hours the machine can spare: one worker on weekday
# daytimes, two otherwise.
#
#   Mon-Fri 07:00-19:00   1 worker
#   all other hours       2 workers
#
# Worker count cannot be changed mid-stage, because each shard is a fixed
# i-of-n slice of its library and a stage that restarts with a different n
# would redo or skip work. So the second shard is suspended instead: SIGSTOP
# costs it nothing but wall-clock, and SIGCONT at 19:00 resumes it exactly
# where it paused, docking pose and all. The whole descendant tree is signalled,
# since the python shard spends its time inside a smina child that would
# otherwise keep both cores busy on its own.
#
#   nohup scripts/governor.sh > results/logs/governor.log 2>&1 &
#
# Stop it with: pkill -f scripts/governor.sh   (then SIGCONT any stopped shard,
# or it stays paused forever: pkill -CONT -f 'scripts/0|scripts/1')

set -u
cd "$(dirname "$0")/.."
mkdir -p results/logs

DAY_WORKERS=${DAY_WORKERS:-1}
NIGHT_WORKERS=${NIGHT_WORKERS:-2}
DAY_START=${DAY_START:-7}
DAY_END=${DAY_END:-19}
TICK=${TICK:-60}

say() { echo "[$(date '+%F %T')] $*"; }

allowed_workers() {
  local dow hour
  dow=$(date +%u)            # 1=Mon .. 7=Sun
  hour=$(date +%-H)
  if [ "$dow" -le 5 ] && [ "$hour" -ge "$DAY_START" ] && [ "$hour" -lt "$DAY_END" ]; then
    echo "$DAY_WORKERS"
  else
    echo "$NIGHT_WORKERS"
  fi
}

# every descendant of a pid, deepest last
tree() {
  local pid=$1 kids
  echo "$pid"
  kids=$(pgrep -P "$pid" 2>/dev/null)
  for k in $kids; do tree "$k"; done
}

# the python processes of shards 1 and above (shard 0 is never suspended)
extra_shards() {
  ps -eo pid=,command= | awk '
    /python3? -I scripts\/[0-9]+_/ && /--shard [1-9][0-9]*\// { print $1 }'
}

# shard 0, the one that keeps running when only one worker is allowed
shard_zero() {
  ps -eo pid=,command= | awk '
    /python3? -I scripts\/[0-9]+_/ && /--shard 0\// { print $1 }'
}

state="" ; want=""
say "governor up: $DAY_WORKERS worker(s) Mon-Fri ${DAY_START}:00-${DAY_END}:00, "\
    "$NIGHT_WORKERS otherwise; tick ${TICK}s"

while :; do
  want=$(allowed_workers)
  pids=$(extra_shards)
  if [ -n "$pids" ]; then
    # one worker means one worker busy, not one worker idle: shards finish at
    # different times, so once shard 0 is done the second shard takes over the
    # single allowed slot instead of leaving the machine doing nothing.
    if [ "$want" -le 1 ] && [ -n "$(shard_zero)" ]; then
      sig=STOP; label="suspended"
    else
      sig=CONT; label="resumed"
    fi
    for p in $pids; do
      for q in $(tree "$p"); do kill -"$sig" "$q" 2>/dev/null; done
    done
    if [ "$state" != "$label" ]; then
      say "$want worker(s) allowed -> second shard $label (pids: $(echo $pids | tr '\n' ' '))"
      state=$label
    fi
  elif [ "$state" != "none" ]; then
    say "$want worker(s) allowed; no sharded stage running"
    state=none
  fi
  sleep "$TICK"
done

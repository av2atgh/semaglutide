# Run schedule under the worker policy

One worker from 07:00 to 19:00 on weekdays, two from 19:00 to 07:00 and at
weekends. `scripts/governor.sh` enforces it continuously by suspending the
second shard, since worker count cannot be changed at a stage boundary without
redoing or skipping compounds (see the header of that script).

## Measured rates

These replace the benchmark figures, which were taken on unrepresentative
ligands and were wrong by an order of magnitude.

| work | rate |
|---|---|
| tier 1, pharmacophore + Morgan | 8.3 ms/compound |
| tier 2, conformers + O3A alignment | 6.0 s/compound at A1, 9.9 s at B |
| docking, exhaustiveness 8 | 30 s/compound |
| docking, exhaustiveness 16, 9 modes | ~60 s/compound |

## Remaining work

| stage | compounds | worker-hours | parallel? |
|---|---|---|---|
| tier2_A1 shard 0 (rebuild) | 10,000 | 16.7 | no, one shard |
| screen_A1 | 1,200 | 10.0 | yes, 2 shards |
| confirm_B in 6X1A | 25 | 0.4 | no |
| select_B vs GCGR, GIPR, GLP-2R | 75 | 0.6 | no |
| confirm_A1 in 6X18 | 25 | 0.4 | no |
| select_A1 vs GCGR, GIPR, GLP-2R | 75 | 0.6 | no |

## Schedule

The binding constraint is that tier2_A1 shard 0 is a single process: it can
occupy only one worker however many are allowed. The second slot that opens at
19:00 would therefore sit idle, and site B's confirmation and counter-screen
depend on nothing in A1, so they are scheduled into it.

| when | worker 1 | worker 2 |
|---|---|---|
| Mon 07:52-19:00 | tier2_A1 shard 0 (11.1 h of 16.7) | - (policy: one worker) |
| Mon 19:00-20:00 | tier2_A1 shard 0 continues | confirm_B, then select_B |
| Mon 20:00-00:35 | tier2_A1 shard 0 finishes (00:35) | idle, nothing independent left |
| Tue 00:35-05:40 | screen_A1 shard 0 | screen_A1 shard 1 |
| Tue 05:40-06:45 | confirm_A1, then select_A1 | - |

Site B is complete and reported in `report_siteB.md`. Site A1 lands Tuesday
breakfast: leads around 05:40, counter-screened by about 06:45.

Two things are queued and will run without attention: the chain rebuilding
tier2_A1 shard 0, which merges both shards and hands back to the runner, and a
one-shot that waits for 19:00 and runs the site B tail in the second slot. The
runner skips any stage whose output already exists, so nothing is redone.

## What this schedule costs

Halving the daytime capacity costs about 5.5 hours on tier2_A1. The larger
cost was the crash recorded in commit 449724f, which discarded 16.3 hours of
shard 0 and is why A1 is a day later than site B.

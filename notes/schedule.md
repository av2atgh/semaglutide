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
| tier 2, conformers + O3A alignment | 10.3 s/compound at A1, 9.9 s at B |
| docking, exhaustiveness 8 | 30 s/compound |
| docking, exhaustiveness 16, 9 modes | ~60 s/compound |

## Remaining work

| stage | compounds | worker-hours | parallel? |
|---|---|---|---|
| tier2_A1 shard 0 (rebuild) | 10,000 | 28.5 at the measured 10.3 s | no, one shard |
| screen_A1 | 1,200 | 10.0 | yes, 2 shards |
| confirm_B in 6X1A, pad 7 (redo) | 25 | 0.4 | no |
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

## Revision, Tuesday 24 November

Site B is complete. Monday night ran, in the second slot: confirm_B in 6X1A
(19:01), select_B (19:30, failed, fixed and rerun 23:14), the source-directed
screen (19:30 to 22:24) and the counter-screen. Results in
`report_source_B.md`, `report_select_B.md` and sections 6.4 and 10 of
`report_screen_coconut_B.pdf`.

Two corrections to the figures above. tier2_A1 is running at **10.3 s per
compound**, not the 6.0 s assumed, so shard 0 finishes about 12:30 Tuesday
rather than 00:35, and the A1 leads land Tuesday evening. And confirm_B has to
be redone: its box, built from danuglipron's extent plus a 5 Å pad, is
16.4 Å across its tight axis and cannot hold a 700 Da ligand, so six of the 25
leads could not be placed at all. Queued at pad 7 for 19:00 tonight.

| when | worker 1 | worker 2 |
|---|---|---|
| Tue 08:00-12:30 | tier2_A1 shard 0 finishes | - (policy: one worker) |
| Tue 12:30-19:00 | screen_A1 shard 0 | - (shard 1 suspended by the governor) |
| Tue 19:00-~21:00 | screen_A1 shards 0 and 1 | confirm_B_6X1A_pad7, then shard 1 |
| Tue ~21:00 | confirm_A1, select_A1 | |

## Plan from Wednesday 25 November: the five remaining items

Capacity under the policy is 36 worker-hours per weekday, 12 in the single
daytime slot (07:00-19:00) and 24 across the two night slots (19:00-07:00).
The five items need about 60 worker-hours in total, so they fit in three
nights. Costs are measured rates from `## Measured rates` above, not estimates.

| item | work | worker-h | shardable |
|---|---|---|---|
| 5 | identify the unnamed source hits | 0 | n/a, done 25 Nov |
| 0 | re-fetch CHEMBL2114788, fetch 5VEW/5VEX | 0 | n/a, done 25 Nov |
| 1 | `statepref`: leads + labels into 5VEW/5VEX | 4.5 | yes |
| 3 | `calib_A1`: 50/50 + 150 decoys at subsite A1 | 3 | yes, 2 shards |
| 2 | ensemble site B: 1,200 into 6X1A and 6X18 | 20 | yes, 2 shards |
| 4 | aglycone library: build, tier 1, tier 2, dock | 32 | yes, 2 shards |

Item 4 is the one whose cost was wrong earlier. Tier 2 on 8,000 compounds at
the measured 10 s each is 22 h by itself, so the item is 32 h and not 12.

### Schedule

| when | workers | work |
|---|---|---|
| Wed 08:00-12:30 | 1 | `statepref` (4.5 h) |
| Wed 12:30-15:30 | 1 | `calib_A1` (3 h) |
| Wed 15:30-19:00 | 1 | ensemble site B, shard 0 (3.5 of 20) |
| Wed 19:00-Thu 03:30 | 2 | ensemble site B, both shards (finishes 03:30) |
| Thu 03:30-07:00 | 2 | aglycone: build, tier 1, tier 2 starts (7 of 32) |
| Thu 07:00-19:00 | 1 | aglycone tier 2 (19 of 32) |
| Thu 19:00-Fri 07:00 | 2 | aglycone tier 2 finishes, docking starts |
| Fri 07:00-15:00 | 1 | aglycone docking finishes |

Deliverables land as: `statepref` and `calib_A1` Wednesday afternoon, the
site B ensemble Thursday breakfast, the aglycone screen Friday afternoon.

### Ordering rationale

`statepref` runs first because it can demote leads, and the ensemble ranks
those same leads -- running it second would mean ranking compounds that
`statepref` has already disqualified. `calib_A1` is next because it is short
and settles whether the method generalises to a polar subsite, which bears on
how much weight any future subsite choice can carry. The ensemble takes the
first full night because it is the remedy for the largest caveat in the site B
report. The aglycone screen is last because nothing depends on it; it adds
chemistry rather than firming up conclusions.

## Revision, Wednesday 25 November, 17:00: one worker until 21:00

The daytime slot was widened to 07:00-21:00, so the second worker now starts
two hours later than the plan above assumed. `scripts/governor.sh` default
`DAY_END` is 21 and the running governor was restarted on it. Wednesday also
started late: nothing ran before 17:00, so the day's twelve single-worker
hours are down to four.

Capacity is now 34 worker-hours per weekday, 14 day plus 20 night, against
about 60 worker-hours of work left. The end-to-end finish does not move,
because the binding constraint was never the daytime hours -- the two long
items run at night either way.

| when | workers | work |
|---|---|---|
| Wed 17:10-21:00 | 1 | `statepref` (3.8 of 3.7 h, finishes) |
| Wed 21:00-Thu 07:00 | 2 | `calib_A1` (3 h), then ensemble site B (16.5 of 20) |
| Thu 07:00-21:00 | 1 | ensemble finishes (3.5 h), aglycone build + tier 1 + tier 2 (10.5 of 32) |
| Thu 21:00-Fri 07:00 | 2 | aglycone tier 2 finishes, docking starts (30.5 of 32) |
| Fri 07:00-09:00 | 1 | aglycone docking finishes |

`statepref` is measured, not estimated: 36 s per docking over the first four,
375 dockings, 3.7 h. It fits the Wednesday remnant exactly, which is why
`calib_A1` moves to the start of the night rather than being squeezed in
front of it.

Deliverables: `statepref` tonight, `calib_A1` before midnight, the site B
ensemble late Thursday morning, the aglycone screen Friday morning.

## Actuals, Thursday 26 November 08:20

Everything planned for Wednesday night and Thursday morning is done, and
ahead of the estimate.

| stage | planned | actual | notes |
|---|---|---|---|
| `statepref` | 4.5 h | 4.4 h | 17:11-21:36, 375 dockings at 49 s |
| `calib_A1` | 3 h | 1.4 h | 21:36-22:59, two workers |
| ensemble site B | 20 h | 8.8 h | 22:59-07:49, 2,400 dockings |
| aglycone build | (not costed) | 23 min | 31,492 scaffolds from 121,621 sugar rows |
| aglycone tier 1 | ~1 h | 12.5 min | 31,492 -> 8,000, 22.8 ms/compound |

The ensemble came in at less than half its estimate because the 20 h figure
assumed the 49 s/docking rate measured on `statepref`, whose compounds are
heavier and whose receptor list is three long; the screen stages run nearer
13 s. The two reference-compound control dockings that reinterpreted the whole
ensemble cost about four minutes.

Remaining: aglycone tier 2 on 8,000 compounds at the measured 10 s each,
22 worker-hours, then docking the top 1,200.

| when | workers | work |
|---|---|---|
| Thu 08:20-21:00 | 1 | aglycone tier 2 (12.7 of 22) |
| Thu 21:00-Fri 01:45 | 2 | aglycone tier 2 finishes |
| Fri 01:45-07:00 | 2 | aglycone docking (10.5 of 13) |
| Fri 07:00-10:00 | 1 | aglycone docking finishes |

So the last of the five items lands Friday mid-morning, against the Friday
afternoon the original plan gave. Items 1, 2, 3 and 5 are complete and in the
report; item 4 is the only one outstanding.

## Status, Friday 27 November 07:45: tier 2 costs 15.8 s, not 10

Items 1, 2, 3 and 5 are complete and written into the report. Item 4, the
aglycone screen, is the only one outstanding and it will land later than
yesterday's note said.

Tier 2 is measured at 15.8 s/compound on shard 0 (4,000 compounds, 63,346 s,
3,963 kept) and 15.5 s on shard 1 from its CPU time, against the 10 s/compound
the estimate used. Shard 1's elapsed time minus its CPU time is 45,731 s,
which matches the governor's suspension window of 45,606 s, so the gap is the
resource policy working and not a stall.

That makes item 4 about 44 worker-hours, not 32:

| part | estimate | actual |
|---|---|---|
| build | not costed | 0.4 h |
| tier 1 | ~1 h | 0.2 h |
| tier 2, 8,000 compounds | 22 h | 35 h |
| docking 1,200 | 9 h | ~9 h (unstarted) |

This is the third estimate for this item -- 12 h, then 32 h, now 44 -- and the
error each time was in tier 2, which is the part that scales with the library
rather than with the lead list. The measured per-compound cost is the number
to use for any future library of this size.

| when | workers | work |
|---|---|---|
| Fri 07:45-14:15 | 1 | tier 2 shard 1 finishes (1,500 left) |
| Fri 14:15-21:00 | 1 | merge, then aglycone docking (6.75 of 9) |
| Fri 21:00-22:00 | 2 | docking finishes |

So the last item lands Friday evening rather than Friday mid-morning.

## Correction, Friday 27 November 12:20: tier 2 was contention, not cost

Tier 2 shard 1 finished at 12:17, not the 14:15 this morning's note predicted.
From 07:45 to 12:17 it did its last 1,500 compounds at 10.9 s each, against the
15.8 s measured on shard 0 and the 15.5 s measured on shard 1 overnight. The
difference is contention: 15.8 s is the two-shard rate, 10.9 s the rate with
one shard alone on the machine. The 10 s the original schedule assumed was
close to right for a single worker; what the schedule got wrong was applying a
single-worker rate to a two-shard stage, and the worker policy means a sharded
stage spends most of a weekday as one worker anyway.

So the number to carry forward for a library of this size is per-compound cost
at the worker count that will actually be in force, not a bare per-compound
cost.

Funnel, complete: 31,492 aglycones -> 8,000 (tier 1, 12.5 min) -> 7,936 aligned
(tier 2) -> top 1,200 to docking, started 12:18. Governor suspended shard 1 at
12:18:43, so docking runs one worker until 21:00.

## Done, Friday 27 November 20:11: all five items complete

Aglycone docking: shard 0 finished 16:26, the governor resumed shard 1 at
16:27 (one worker still, since shard 0 had exited), shard 1 finished 20:11.
1,199 of 1,200 scored, one lost to a conformer failure, 1,167 past the hotspot
filter. Earlier than the 22:00 estimate because the suspended shard was
resumed as soon as the other freed the worker slot, rather than at 21:00.

Actual cost of item 4: tier 1 12.5 min, tier 2 ~24 h wall across two shards,
docking 8 h wall. Three estimates were given for this item (12 h, 32 h, 44 h)
and all three were wrong in tier 2, for the reason recorded above: a
per-compound rate measured under contention applied to a stage whose worker
count the policy varies.

Result is written into the report (sec:aglycone, tab:aglyhits), caveat 3
softened, front summary and conclusion updated, PDF rebuilt at 34 pages.

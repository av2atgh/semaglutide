# Site A1: the semaglutide peptide subsite

Complete. Full write-up in section 11 of `report_screen_coconut_B.pdf`; this
is the short version.

1,196 compounds docked into the peptide 7-12 subsite of GLP-1R in 7KI0
(512 A^2) from the same COCONUT funnel as site B.

## Cleaner chemistry than site B

| | A1 | B |
|---|---|---|
| pocket | 512 A^2, polar, deep | 737 A^2, lipophilic, two-lobed |
| best dG | -12.15 | -13.66 |
| best rec | 0.73 | 0.79 |
| mean MW | 456 Da | 545 Da |
| NP-like (Ertl >= 1.0) | **948 of 1,196** | 302 of 1,200 |

The smaller polar subsite scores weaker, as less buried surface must, but 79%
of what it ranks is a genuine natural product against 25% at site B. The
synthetic contamination of caveat 3 is a site B problem.

## Confirms in a second structure

| | A1: 7KI0 -> 6X18 | B: 6XOX -> 6X1A pad 7 |
|---|---|---|
| Spearman dG | **+0.810** | -0.178 |
| mean \|ddG\| | **0.41** kcal/mol | 5.35 |
| cannot be placed | **0** | 4 |

## And is not selective, irreparably

| | GCGR | GIPR | GLP-2R |
|---|---|---|---|
| mean dG over the A1 leads | **-10.97** | -10.71 | -10.23 |
| mean delta | -0.17 | +0.09 | +0.57 |

Mean dG at GLP-1R is -10.80, so the leads bind the glucagon receptor slightly
better than the target. Mean selectivity 0.17 kcal/mol, a third of the
replicate error bar. 9 of 25 nominally selective, **none past 1 kcal/mol**,
3 preferring an off-target by more than 1. Site B: 21 of 25, 11 past
1 kcal/mol, mean 1.34.

This was predictable from the sequences. The A1 subsite receives the agonist
N-terminus, and that epitope is conserved by function:

    GLP-1    H A E G T F T S D V
    GIP      Y A E G T F I S D Y
    glucagon H S Q G T F T S D Y
    GLP-2    H A D G S F S D E M

A molecule that successfully mimics peptide 7-12 **cannot** be selective: the
better it does the job, the less it discriminates between four receptors that
all do that job. Not a deficiency of these compounds or this screen -- a
property of the target choice. A1 was picked as the activation-critical
subsite, which was right about mechanism and wrong about druggability.

## What is missing

**A1 was never calibrated.** The runner has `calib_B` and no `calib_A1`: no
property-matched decoys, no ROC, no EF. The confirmation and counter-screen
above compare dG across structures and receptors and do not use the composite
weights, so they stand. Any ranking of A1 compounds against each other does
not, so **no lead table is published**; identities stay in
`results/screen/coconut_A1/scores.csv`. Site B's ranking was read only after
its assay was shown to enrich. Building `calib_A1` is the first thing to do if
this subsite is revisited.

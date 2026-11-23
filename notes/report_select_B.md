# Counter-screen: are the site B leads selective for GLP-1R?

The 25 NP-filtered site B leads docked into the three closest class B1
receptors with the same box, carried from 6XOX by receptor superposition
(see the header of `scripts/06_selectivity.py` for the bug this replaced).

Positive delta = weaker at the off-target = selective for GLP-1R.

| | GCGR 6LMK | GIPR 7DTY | GLP-2R 7D68 |
|---|---|---|---|
| sequence identity to GLP-1R, aligned | 53% | 51% | 49% |
| mean dG over the 25 leads | -10.63 | -9.59 | -9.99 |
| mean delta | +0.78 | +1.84 | +1.40 |

Mean dG at GLP-1R is -11.41, so **mean selectivity is 1.34 kcal/mol**.

| | of 25 |
|---|---|
| selective at all three panels | 21 |
| selective by >1 kcal/mol at all three, i.e. past the stereo error bar | 11 |
| >=1 kcal/mol *better* at some off-target | 2 |

## What this settles and what it does not

**Caveat 2 of the site B report is relieved, not dismissed.** The worry was
that the winning chemotype is the classic promiscuous one, and that a compound
scoring equally at all four class B1 receptors is telling us about itself
rather than about GLP-1R. The leads do not score equally: 21 of 25 prefer
GLP-1R and the deltas scatter from -2.27 to +3.33, which is what a real
counter-screen looks like. But 1.34 kcal/mol is a modest margin, about one
log unit of affinity, against a within-skeleton stereo spread of 0.52 kcal/mol
(`report_source_B.md`). Only the 11 compounds clearing 1 kcal/mol at all three
panels should be called selective.

**GCGR is the hard one**, as its 53% identity predicts: mean delta +0.78
against +1.84 at GIPR. Both promiscuous leads are promiscuous specifically
against GCGR, and any compound taken forward needs a measured glucagon
receptor counter-assay.

## Per-lead, against the numbering of the site B report

| report # | compound | class | GCGR | GIPR | GLP-2R | verdict |
|---|---|---|---|---|---|---|
| 1 | Oriciacridone A | dimeric acridone alkaloid | +1.96 | +2.45 | +2.05 | **selective** |
| 12 | CNP0292570 | dibenzylbutyrolactone lignan | +1.75 | +1.99 | +2.80 | **selective** |
| 10 | CNP0144995 | neolignan | +0.73 | +2.79 | +2.78 | mixed, weak at GCGR |
| 11 | CNP0098059 | oligomeric stilbene | +0.89 | +2.24 | +1.55 | mixed, weak at GCGR |
| 7 | CNP0216679 | proanthocyanin | +1.43 | +1.88 | +1.31 | **selective** |
| 2 | CNP0204112 | chalcone dimer | +0.73 | +2.02 | +1.83 | mixed, weak at GCGR |
| 4 | CNP0198812 | 2-arylbenzofuran | +1.33 | +1.24 | +1.57 | **selective** |
| 5 | CNP0099843 | macrocyclic polyketide | -0.05 | +0.93 | +1.00 | not selective |
| 6 | CNP0563295 | flavan-3-ol dimer | +0.78 | +1.37 | +0.64 | not selective |
| 9 | CNP0367551 | 2-arylbenzofuran | +0.25 | +0.88 | -0.29 | not selective |
| - | CNP0544263 | - | **-1.97** | +1.42 | +0.77 | **GCGR-preferring** |

Entries 3 and 8 of the report, mahuannin D and waikikiamide B, are not in the
25 because the counter-screen takes the top of `leads_nplike.csv`.

**The ranking by selectivity is not the ranking by score.** Lead 1 holds up on
both. But lead 9, which had the best contact-fingerprint recovery in the whole
screen at rec 0.67, is among the least selective, while lead 12, the lowest-
scoring of the twelve, is the second most selective. Selectivity is
information the composite does not contain, and it reorders the list.

## Recommendation, unchanged in kind

Oriciacridone A and CNP0292570 are the two compounds that survive both the
score and the counter-screen. Neither is a substitute for a cAMP assay, which
remains the only thing that separates an agonist from a binder.

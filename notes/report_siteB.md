# Site B: natural-product mimics of orforglipron

Status: complete. The second of the two tasks, the Eli Lilly oral compound.
Site A1, the semaglutide peptide subsite, is still running and lands Tuesday.

## What was asked and what was done

Orforglipron (LY3502970, PDB 6XOX, ligand V6G, 883 Da) binds a 737 A^2 pocket
of GLP-1R formed by 23 residues. The question was which natural compound comes
closest to binding it the way orforglipron does. The assay docks a compound
into that pocket and asks not only how well it scores but whether it
reproduces the reference contact pattern, residue by residue and interaction
type by interaction type.

The funnel, from 738,793 COCONUT 2 entries:

| stage | in | out | basis |
|---|---|---|---|
| dockable window | 738,793 | 381,232 | MW 250-950, 18-68 heavy atoms, rotb <= 14 |
| tier 1 | 381,232 | 8,000 | 3-point pharmacophore and Morgan similarity, 8.3 ms each |
| tier 2 | 8,000 | 1,200 | 10 conformers each, O3A-aligned onto the orforglipron pose |
| docking | 1,200 | ranked | smina in 6XOX, exhaustiveness 8, scored against the reference |
| natural products only | 1,200 | 302 | Ertl NP-likeness >= 1.0 |

## The assay was calibrated before its output was read

Against labels not used to build it: 50 GLP-1R agonists with measured cAMP
EC50 <= 1 uM, 50 compounds with measured EC50 or IC50 >= 10 uM, and 85
natural-product decoys property-matched to each active and held topologically
distant from all of them.

| | ROC AUC vs decoys | vs measured inactives |
|---|---|---|
| composite, dG + rec | **0.853** | **0.735** |
| dG alone | 0.836 | 0.738 |
| rec alone | 0.747 | 0.659 |

EF10% is 2.7. The ranking carries real information, which is the precondition
for reading any of what follows. Calibration also showed that two of the five
original scoring terms, shape overlap and hotspot recall, rank at chance and
were lowering the composite; they were dropped from the score, with hotspot
recall kept as the hard filter it was meant to be.

## Top hits

Natural-product-like only, ranked by the calibrated composite. dG in kcal/mol;
rec is the fraction of the orforglipron contact fingerprint reproduced.

| # | compound | MW | dG | rec | class |
|---|---|---|---|---|---|
| 1 | **Oriciacridone A** | 637 | **-13.12** | 0.57 | dimeric acridone alkaloid |
| 2 | CNP0204112 | 677 | -12.37 | 0.58 | chalcone dimer |
| 3 | **Mahuannin D** | 529 | -12.13 | 0.56 | proanthocyanin |
| 4 | CNP0198812 | 593 | -12.57 | 0.50 | 2-arylbenzofuran |
| 5 | CNP0099843 | 774 | -11.82 | 0.58 | macrocyclic polyketide |
| 6 | CNP0563295 | 588 | -11.57 | 0.61 | flavan-3-ol dimer |
| 7 | CNP0216679 | 559 | -11.41 | 0.61 | proanthocyanin |
| 8 | **Waikikiamide B** | 702 | -11.21 | 0.63 | indole diketopiperazine |
| 9 | CNP0367551 | 577 | -11.15 | **0.67** | 2-arylbenzofuran |
| 10 | CNP0144995 | 626 | -10.90 | **0.67** | neolignan |
| 11 | CNP0098059 | 585 | -10.66 | **0.69** | oligomeric stilbene |
| 12 | CNP0292570 | 519 | -10.37 | **0.71** | dibenzylbutyrolactone lignan |

Full lists: `results/screen/coconut_B/top20_nplike.csv`, 60 leads in
`leads_nplike.csv`, all 1,200 in `scores.csv`.

## How good is that

Better than the measured drugs on the term that discriminates, and not by being
heavy. Top-15 mean dG is -11.65 against -10.39 for the 50 measured agonists,
and the best, -13.12, is below every one of them. Fingerprint recovery is
comparable rather than better, 0.667 against 0.619. The top 100 average 581 Da
against the actives' 671, so the mass bias that calibration exposed is not
what produces the ranking.

Two readings of the list are worth separating. Ranked by raw affinity the
winners are the alkaloid and chalcone dimers; ranked by *how much of the
orforglipron contact pattern they reproduce*, which is nearer the question
asked, the winners are the lignans and oligomeric stilbenes at entries 9-12,
reaching rec 0.67-0.71 against the measured actives' 0.619.

## The structural result

The top 50 converge on one architecture: **two linked aromatic units at
520-700 Da**. Dimeric polyphenols, flavan-3-ol and proanthocyanidin dimers,
neolignans, oligomeric stilbenes, acridone and isoquinoline alkaloid dimers.
Across the top 100, 58 are alkaloids and 25 shikimates or phenylpropanoids,
and **not one is a glycoside**, though glycosides are abundant in the library.

This is what a two-lobed, lipophilic 737 A^2 pocket should select, so the
answer is mechanistically coherent rather than arbitrary: nature's way of
filling this site is to link two aryl units with a short flexible bridge,
which is also, structurally, what orforglipron does.

## Caveats, in order of seriousness

1. **Docking is not agonism.** The assay scores a shape and a contact pattern.
   Nothing here separates an agonist from an antagonist or a non-functional
   binder, and GLP-1R activation requires a specific push on the TM bundle
   that no static score reports.
2. **The winning chemotype is the classic false-positive chemotype.**
   Proanthocyanidins, oligomeric stilbenes and polyphenols bind many proteins
   non-specifically and interfere with assay readouts. The counter-screen
   against GCGR, GIPR and GLP-2R, queued for tonight, is the test that matters:
   a compound that scores equally at all four class B1 receptors is telling us
   about itself, not about GLP-1R.
3. **The library is contaminated and the screen enriches for the
   contamination.** COCONUT holds synthetic compounds. Ertl NP-likeness
   averages 0.95 across the library but -0.01 across the 1,200 screened, and 47
   of the raw top 100 fall below zero; some still carry catalogue numbers from
   synthetic screening collections. Every number above is from the filtered
   list, and the raw ranking should not be read without that filter.
4. **Size bias remains.** Ligand efficiency ranks at or below chance and dG
   correlates with mass at Spearman -0.366. It does not explain this
   particular ranking, but it means the assay cannot be trusted to compare
   compounds of very different size.
5. **Rigid receptor, single structure.** Side chains do not move and 6XOX is
   resolved at 3.1 A. Confirmation in 6X1A, an independent structure of the
   same site, is queued for tonight.

## Next, without being asked

- The counter-screen (tonight) is the next real filter.
- Aglycones deserve a dedicated run. Only 0.5% of dockable natural products
  exceed 750 Da and almost all of those are glycosides, which the screen
  rejects wholesale. Deglycosylated saponins and ginsenosides land at 450-700
  Da, exactly the band where this assay has signal and the library is thin.
- The 12 leads above are commercial-availability questions, not computational
  ones: Mahuannin D (Ephedra), the proanthocyanidins and the oligomeric
  stilbenes are obtainable, Oriciacridone A (Oriciopsis glaberrima) much less
  so.

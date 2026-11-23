# Source-directed screen: the hits' own organisms, screened again

Logic: screen -> hits -> source organisms -> everything those organisms make ->
screen again. The first screen sampled each genus through a property window
built for absorbable compounds; that window removes lipophilic donor-rich
polyphenols, which is most of what these genera make. Rather than relax the
window over all 738k compounds, it was relaxed only for the eight genera the
screen itself nominated (`scripts/17_build_source_set.py`).

1,016 compounds built from LOTUS, tier-2 aligned, top 500 docked in 6XOX with
the same calibrated score as the main screen.

## The premise is confirmed

**45 of the top 50 would have been rejected by the main screen's property
window.** The window, not the chemistry, is why these compounds were missing.

## Stereoisomer duplicates set the assay's precision

100 of the 362 distinct skeletons in the docked 500 appear as 2-7 recorded
stereoisomers. Docking the same skeleton with different stereochemistry gives:

| within-skeleton spread | median | 90th pct |
|---|---|---|
| dG | 0.52 kcal/mol | 1.34 |
| composite | 0.31 | 1.02 |
| rank, of 500 | 50 | 133 |

Between-compound sd of the composite is 0.88. The assay therefore resolves
different compounds only about three times better than it resolves the same
compound drawn twice, and **a rank difference smaller than about 50 places
means nothing**. This is a replicate-based error bar the main report lacks and
it applies to the site B leads equally.

All ranks below collapse each skeleton to its best-scoring stereoisomer:
362 entries.

## Top hits, one per skeleton

| # | compound | MW | dG | rec | stereo entries | organisms |
|---|---|---|---|---|---|---|
| 1 | **Kuwanol E** | 651 | -12.79 | 0.77 | 3 | *M. alba* |
| 2 | SRC00235 | 647 | -12.98 | 0.72 | 3 | *M. alba*, *M. mongolica* |
| 3 | SRC00047 | 679 | -12.80 | 0.72 | 4 | *M. alba*, *australis*, *bombycis*, *indica*, *mongolica* |
| 4 | SRC00572 | 709 | -11.99 | 0.77 | 4 | *Morus* |
| 5 | SRC00467 | 631 | **-13.87** | 0.60 | 3 | *M. alba*, *M. lhou* |
| 6 | **Mulberrofuran G** | 563 | -12.02 | 0.72 | 7 | *M. alba*, *M. lhou* |
| 7 | **Chalcomoracin** | 649 | -12.26 | 0.70 | 4 | *M. alba*, *mongolica*, *notabilis* |
| 8 | SRC00597 | 695 | -11.61 | 0.74 | 2 | *M. mongolica* |
| 9 | SRC00498 | 649 | -12.49 | 0.66 | 1 | *M. insignis* |
| 10 | **Kuwanon R** | 663 | -12.21 | 0.67 | 1 | *M. alba*, *australis*, *bombycis* |
| 11 | **Artonin I** | 693 | -12.28 | 0.66 | 2 | *M. alba* |
| 12 | SRC00308 | 649 | -12.15 | 0.67 | 3 | *M. macroura* |

Five of the twelve have no trivial name in PubChem, only SCHEMBL or DTXSID
identifiers, so they are recorded structures without a commercial supplier.

## The two compounds this screen was built for

| compound | collapsed rank of 362 | dG | rec |
|---|---|---|---|
| **Mulberrofuran G** | **6** | -12.02 | 0.72 |
| **Kuwanon G** | **167** | -9.10 | 0.43 |

This is the answer to the question the screen was built to ask, and it splits
the two compounds that the dose and extraction sections treated together.

- **Mulberrofuran G earns its place.** Excluded from the main screen by 0.10 of
  a log unit in clogP, it ranks 6th of 362 against its own genus and would have
  entered the site B lead list. Its dG, -12.02, sits inside the site B top 12.
- **Kuwanon G does not.** It ranks 167th, mid-pack, with dG -9.10 against the
  measured agonists' mean of -10.39. By this assay it is an ordinary *Morus*
  polyphenol, and it was nominated by the literature, not by the screen.

Sections 7-9 of `report_screen_coconut_B.tex` weight the two equally because
neither had been scored when they were written. The kitchen-extraction dose
model, which is built on kuwanon G content, is therefore built on the weaker of
the two compounds and should be re-anchored on mulberrofuran G.

## Morus dominance is partly a database artifact

401 of the 500 docked compounds are *Morus*, against 30 *Ephedra*, 24 *Vepris*,
22 *Jaspis*. LOTUS simply holds far more *Morus* records, because *Morus*
polyphenols have been worked on for forty years. "44 of the top 50 are *Morus*"
is therefore partly sampling, and the right statement is that *within* the
genera the screen nominated, the Diels-Alder adducts and prenylated
2-arylbenzofurans of *Morus* are the best-scoring chemotype available.

## What this does not change

The ceiling. The source screen's best dG, -13.87, and best rec, 0.77, are
within noise of the main screen's -13.66 and 0.79 over 1,200 compounds.
Relaxing the window for these genera recovered compounds that belong in the
lead list; it did not produce a better lead than the library already had. And
docking is still not agonism: nothing here distinguishes an agonist from an
antagonist, which is what the queued counter-screen and a cAMP assay are for.

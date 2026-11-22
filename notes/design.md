# Computational assay design: natural-product mimics of semaglutide and of the Lilly oral agonist

Status 2026-11-21. Numbers quoted here are computed by the code in this repo
(`scripts/01_reference_interfaces.py`, `scripts/03_validate_selfdock.py`) and are
reproduced in `results/`.

## 1. What the target actually is

Semaglutide is a GLP-1(7-37) analogue (Aib8, Lys26-γGlu-AEEA-AEEA-C18 diacid,
Lys34Arg) and acts on **GLP-1R** (UniProt P43220), a class B1 GPCR. It is
GLP-1R selective: GLP-2R is the teduglutide receptor and is not a semaglutide
target, so GLP-2R enters here only as a counter-screen, together with GCGR and
GIPR (`targets.PANEL`). Orforglipron (LY3502970) is a non-peptide agonist of the
same receptor, so both tasks are GLP-1R tasks and share one code path.

Reference complexes (all resolved, all fetched from the PDB):

| PDB | ligand | role | resolution |
|---|---|---|---|
| 7KI0 | semaglutide (chain P + WF1) | complete semaglutide epitope | 2.5 Å |
| 4ZGM | semaglutide backbone + ECD | ECD epitope, highest resolution | 1.8 Å |
| 6X18 | GLP-1(7-36) | separates semaglutide-specific contacts | 2.1 Å |
| 6XOX | orforglipron / LY3502970 (comp V6G) | Lilly oral agonist pocket | 3.1 Å |
| 6X1A | danuglipron / PF-06882961 (comp UK4) | second non-peptide chemotype | 2.5 Å |

## 2. The constraint that sets the design

Measured interface sizes (Shrake–Rupley, `interface.buried_area`):

| ligand | buried area | contact residues | ECD / TMD |
|---|---|---|---|
| semaglutide (7KI0) | 1669 Å² | 45 | 14 / 31 |
| orforglipron (6XOX) | 737 Å² | 23 | 2 / 21 |

A natural product in the drug-like window (MW 250–750, 18–55 heavy atoms)
buries at most ~400–600 Å². **Whole-epitope mimicry of semaglutide by a single
natural product is therefore geometrically impossible**, by a factor of about
three. Any screen that reports "natural semaglutide" on a docking score alone
is reporting an artefact.

So the semaglutide epitope is decomposed into subsites along the peptide
(`interface.PEPTIDE_SUBSITES`), each with its own box and its own reference
fingerprint:

| subsite | peptide residues | buried area | contact residues | character |
|---|---|---|---|---|
| A1 | 7–12 | 512 Å² | 18 | deep in the TM bundle; the segment that drives activation |
| A2 | 13–20 | 445 Å² | 10 | upper TMD / ECL walls |
| A3 | 21–36 | 755 Å² | 18 | ECD groove; affinity, not activation |

Seven residues are shared between subsite A1 and the orforglipron pocket
(Leu141, Leu144, Tyr145, Tyr148, Met233, Leu384, Leu388), so the two assays are
not independent: the non-peptide pocket abuts the upper rim of the deep peptide
subsite. A compound that scores in both is the most interesting outcome, and
also the one most likely to be an artefact of the shared hydrophobic wall.

A1 and A2 are each the size of one drug-like molecule. A1 is the target of
choice for an agonist mimic; A3 would, at best, give a competitive blocker of
peptide binding. This is the honest reformulation of the first task: *find a
natural product that reproduces the A1 interaction pattern of the semaglutide
N-terminus*, not one that reproduces semaglutide.

The second task has no such problem. Orforglipron occupies a single
small-molecule pocket (737 Å², 23 residues, essentially all TMD plus Trp33 of
the ECD), with hotspots Trp33, Pro137, Glu138, Leu141, Tyr145, Lys197, Leu201,
Phe230. That pocket is natural-product sized, and it is the one with a real
chance of a hit.

## 3. Assay stages

| stage | script | what it does | pass criterion |
|---|---|---|---|
| 0 | `00_fetch_structures.py` | fetch PDB entries, inventory chains and ligands | declared chain/ligand ids match the files |
| 1 | `01_reference_interfaces.py` | typed contacts, fingerprint, hotspot bits, subsite boxes, buried area | reference contacts match the published site |
| 2 | `03_validate_selfdock.py` | redock the crystal ligand from its SMILES (geometry discarded) | top-pose RMSD < 2.0 Å, hotspot recall ≥ 0.5 |
| 3 | `02_build_controls.py` | resolve the annotated control sets through PubChem | no structure typed by hand |
| 4 | `04_screen.py` | prepare 3D, dock into the reference box, score every pose against the reference fingerprint | hotspot recall ≥ 0.5, zero clashes |
| 5 | `05_calibrate.py` | property-matched decoys, ROC AUC and EF1% for the composite and for each component | AUC > 0.7 before the screen is believed |
| 6 | `06_selectivity.py` | redock the survivors into GCGR / GIPR / GLP-2R | Δcomposite favours GLP-1R |

## 4. Scoring

Five in-place measures per pose (no realignment: poses and reference share the
receptor frame), in `score.py`:

- `dG` smina score, kcal/mol — affinity proxy, and `ligand_efficiency` = dG per heavy atom;
- `rec` weighted recovery of the reference interaction fingerprint, where a bit
  is (receptor residue, interaction type) with types hydrophobic / polar /
  ionic / aromatic and weights equal to atom-pair counts;
- `hot` recall of the reference hotspot bits (the ≥ 8 most contacted residues),
  used as a **filter**, not only as a score;
- `shape` 1 − shape-Tanimoto distance to the reference pose;
- `pharm` fraction of reference pharmacophore features (donor, acceptor,
  aromatic, hydrophobe, ionizable) reproduced within family-specific tolerance.

Composite = weighted mean of within-run z-scores, weights
`{dG 1, rec 1, hot 1, shape 0.5, pharm 0.5}`, reported with every ranking. It
ranks; it is not an energy. For subsite A1 there is no small-molecule reference
pose, so `shape` and `pharm` are undefined and the composite reweights to the
remaining three.

## 5. Validation so far

Danuglipron redocked into 6X1A: crystal pose scores −12.7 kcal/mol; top docked
pose −13.1 kcal/mol at **1.94 Å** RMSD (best of 6 poses 0.97 Å), fingerprint
recovery 0.78, hotspot recall 0.87, pharmacophore overlap 0.91, no clashes. The
assay reproduces the pose of the ligand it was built from. Orforglipron (65
heavy atoms, 883 Da, far more rotatable bonds) is the harder control and is run
with higher exhaustiveness.

## 6. Libraries

`library.py` loads any SMILES/CSV file, standardises (largest fragment,
uncharge, sanitise), dedupes, applies the screening window and attaches an
NP-likeness score (Ertl). Intended sources, in order of use: COCONUT 2
(~7×10⁵ natural products), LOTUS (with taxonomic provenance, so a hit can be
traced to an organism), NPASS, CMAUP, FooDB (dietary reachability). The
Note that the screening window (MW ≤ 750) excludes orforglipron itself (883 Da)
and the peptides: reference and control compounds are therefore screened with
`--nofilter`, while the window stays in force for library compounds, where the
point is to find something a plant actually makes and a gut actually absorbs.

The annotated control set `data/ligands/controls.tsv` (87 compounds resolved
through PubChem) carries the synthetic agonists, the PAM/NAM controls, and the
natural products with published GLP-1-axis claims — the latter are *claims to
be tested*, mostly secretion assays with no evidence of receptor binding.

## 7. Known limits

- Docking ranks binding, not agonism. A site-faithful pose in A1 or in the
  orforglipron pocket is a hypothesis about binding; activation needs the
  downstream stage (TM6 / central polar network signature, MD stability, then
  cAMP assay).
- Rigid receptor, single protonation state, no membrane, no explicit water. The
  orforglipron pocket is partly lipid-facing, which the scoring function treats
  crudely.
- 6XOX is 3.1 Å: side-chain positions in the reference fingerprint carry real
  uncertainty, which is why 6X1A (2.5 Å) is kept as an independent reference for
  the same pocket and hits are required to behave in both.
- Ligand typing fails silently for a few chemotypes: BETP (a sulfoximine-like
  S(+)(O-) group) produces no pose at all, so the control set reports 86 of 87
  dockable. Such failures are printed, never scored as zeros.
- Natural products are enriched in aggregators, redox-cyclers and
  pan-assay-interference scaffolds; glycosides and saponins that score well will
  usually be unable to reach a TMD pocket in vivo. Permeability and
  promiscuity filters belong in stage 4, not after it.

## 8. Next steps

1. Decoy calibration on both sites (needs a library pool downloaded).
2. Full COCONUT/LOTUS screen on the orforglipron pocket (assay B) and on A1.
3. Selectivity counter-screen, then shortlist with taxonomic provenance.

## Calibration of assay B (2026-11-21)

The assay was calibrated before the screen was read, against labels that were
not used to build it: 50 GLP-1R agonists with measured cAMP EC50 <= 1 uM and 50
compounds with measured EC50/IC50 >= 10 uM, both from ChEMBL, plus 102
natural-product decoys drawn from COCONUT and matched to each active on MW,
clogP, HBD, HBA, rotatable bonds and charge while held below Morgan Tanimoto
0.35 to every active. 185 of 202 produced a pose. Docking and scoring were
identical to the screen (6XOX, exhaustiveness 8).

ROC AUC, actives against each reference set:

| term | vs matched decoys | vs measured inactives |
|---|---|---|
| dG | 0.836 | 0.738 |
| rec | 0.747 | 0.659 |
| pharm | 0.672 | 0.557 |
| bit_recall | 0.664 | 0.543 |
| hot | 0.620 | 0.640 |
| shape | 0.536 | 0.445 |
| ligand_efficiency | 0.555 | 0.360 |
| composite, dG + rec | **0.853** | **0.735** |
| composite, original weights | 0.792 | 0.697 |

Three things follow.

The assay enriches. EF10% is 2.7 against matched decoys, so the ranking carries
information and the screen is worth reading.

Two of the five scoring terms carry none. shape and hot sit at chance and lower
the composite when weighted, so COMPOSITE_W became {dG, rec}; hot remains the
hard filter it was always meant to be, and shape and pharm remain reported
columns. Six weightings were compared on these 185 compounds, so the margin
between dG + rec (0.853) and dG alone (0.836) is inside the noise; the pair is
kept because rec is the only term that encodes binding in the reference manner.

Size is the open confound. ligand_efficiency is at or below chance (0.555,
0.360) and dG correlates with mass (Spearman -0.366), while the actives average
671 Da against 579 for the decoys. Part of this is real, since the pocket is
large and orforglipron is 883 Da, but it means the screen will preferentially
retrieve the heaviest compounds the library offers, and that normalising the
score for size removes the discrimination entirely. Leads should be read with
their mass in view, and a size-matched comparison belongs in any follow-up.

## Site B screen (2026-11-22)

1,200 tier-2 survivors docked into 6XOX and scored against the orforglipron
pose. The leaders score better than the measured actives on the term that
discriminates: top-15 mean dG -11.65 against -10.39 for the 50 ChEMBL agonists,
with the best at -13.12, below every measured active. rec is comparable rather
than better (0.667 against 0.619). They are also lighter than the actives, 581
Da mean in the top 100 against 671, so they are not winning through the mass
bias the calibration exposed, which is the one encouraging thing that can be
said about that confound here.

The hotspot filter passed 1,195 of 1,200 and is therefore doing no work at this
stage, consistent with its chance-level AUC. Tier 2 has already selected for
compounds that can occupy the site.

Synthetic contamination is the finding that matters. COCONUT holds entries that
are not natural products, and the screen enriches for them: Ertl NP-likeness
averages 0.95 across the library, -0.01 across the 1,200 screened, and 47 of
the top 100 fall below zero. Several are recognisable synthetic screening
compounds, including a naphthalene-oxadiazole tetrahydroimidazopyridine series
and one entry still carrying its NCGC catalogue number. Since the question
asked is which natural compound comes closest, the ranking is also reported
restricted to np_score >= 1.0, which retains 302 of the 1,200, in
results/screen/coconut_B/leads_nplike.csv.

That restricted ranking is led by Oriciacridone A, a dimeric acridone alkaloid,
and then by dimeric and oligomeric polyphenols: a chalcone dimer, Mahuannin D,
2-arylbenzofurans, flavan-3-ols, proanthocyanins, neolignans, oligomeric
stilbenes, and the indole diketopiperazine Waikikiamide B. The pattern is
consistent across the top 50: two linked aromatic units at 520-700 Da, which is
what a 737 A^2 two-lobed pocket would be expected to select.

It is also the chemotype most likely to be a false positive. Proanthocyanidins,
oligomeric stilbenes and polyphenols generally are frequent hitters that bind
many proteins non-specifically and interfere with assay readouts, and docking
scores a shape and a contact pattern, not agonism: nothing here distinguishes
an agonist from an antagonist or a non-functional binder. The counter-screen
against GCGR, GIPR and GLP-2R will remove compounds that bind every class B1
receptor equally, and is the next thing worth reading.

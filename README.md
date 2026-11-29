# semaglutide

Search for the closest natural compound that could act like semaglutide, by
structure-based assay against **GLP-1R** (UniProt P43220).

Two assays, one code path:

- **assay A** — the orthosteric site of semaglutide itself (PDB 7KI0, 4ZGM),
  decomposed into subsites A1/A2/A3 because the full epitope (1669 Å² buried
  over 45 residues) is ~3× larger than any drug-like molecule can cover. A1
  (peptide residues 7–12, 512 Å², deep in the TM bundle) is the
  activation-critical subsite and the real target of task 1.
- **assay B** — the non-peptide pocket of the Lilly oral agonist orforglipron
  (LY3502970, PDB 6XOX; and danuglipron, PDB 6X1A). 737 Å² over 23 residues:
  natural-product sized, so this is where a hit is plausible.

The design, the measured numbers behind those statements, and the known limits
are in [`notes/design.md`](notes/design.md).

## Status

| step | state |
|---|---|
| structures fetched, chains and ligands verified against the files | done |
| reference interfaces, fingerprints, hotspots, subsite boxes | done (`results/reference/`) |
| self-dock controls | done: danuglipron 1.94 Å top pose (0.97 Å best of 6), hotspot recall 0.87; orforglipron 2.12 Å (1.23 Å best of 4), recall 0.86 |
| annotated control set resolved through PubChem | done: 87/88 compounds (`data/ligands/controls.csv`) |
| screening pipeline, scoring, filters, selectivity counter-screen | code in place, smoke tested on both sites: danuglipron ranks first in site B (dG -10.8, hotspot recall 0.79) and in subsite A1 (-9.0, 0.57), above the NAM, forskolin, berberine and quercetin (`results/screen/smoke_*`) |
| screening library | COCONUT 2 (11-2026, CC0) downloaded: 738,793 entries -> 372,457 dockable; LOTUS v11 for organism provenance. `notes/libraries.md` |
| library funnel: prefilter tiers 1 (Gobbi pharmacophore + Morgan) and 2 (O3A alignment onto the reference pose, shape/pharmacophore/clash in the receptor frame) | code in place, smoke tested |
| decoy calibration (ROC AUC, EF1%) | ready to run now that a pool exists |
| production screen of COCONUT / LOTUS | not started |

## Layout

```
src/semaglutide/   struct  mmCIF reader, PDB writer
                   interface  typed contacts, fingerprints, SASA, subsites
                   ligands  reference-ligand extraction, 3D prep
                   dock  smina driver
                   score  pose scoring against the reference fingerprint
                   library  library loading, filters, NP-likeness, decoys
                   screen  screening core shared by the scripts
                   align  Kabsch, for carrying a box between class B1 receptors
                   targets  the reference structure table
scripts/           00..06 the assay stages, 10 library provenance
data/structures/   downloaded mmCIF (gitignored) + inventory.json
data/ligands/      controls.tsv (annotated names) -> controls.csv (resolved)
results/           reference interfaces, self-dock, screens, calibration
notes/design.md    assay design, measured interface sizes, limits
```

## Running it

```sh
conda create -n smina -c conda-forge smina        # docking engine + openbabel
python3 scripts/00_fetch_structures.py
python3 scripts/01_reference_interfaces.py
python3 scripts/03_validate_selfdock.py 6X1A 6XOX
python3 scripts/02_build_controls.py
python3 scripts/04_screen.py --target 6XOX --library data/ligands/controls.csv --tag controls_B
python3 scripts/04_screen.py --target 7KI0 --subsite A1 --library data/ligands/controls.csv --tag controls_A1
python3 scripts/06_selectivity.py --from results/screen/controls_B --top 10 --tag sel_B
```

RDKit, numpy, pandas, scipy and matplotlib come from the base anaconda python;
only the docking engine needs its own environment (`environment.yml` builds a
self-contained one, but conda-forge `smina` alone is enough, and `dock.py`
finds it in `~/anaconda3/envs/smina/bin` or via `$SMINA_BIN`).

Nothing here is a structure typed from memory: ligands come from the PDB
chemical component dictionary, control compounds from PubChem by name.

## Licence

Code, scripts and the written report are MIT licensed; see `LICENSE`.

Third-party data retains its upstream licence and is not covered by the MIT
grant: COCONUT 2 is CC0, LOTUS is CC BY 4.0, and the ChEMBL activity records
under `data/ligands/` are CC BY-SA 3.0, whose share-alike condition travels
with any redistribution of them. Structures are from the PDB. Provenance and
download URLs for each are in `notes/libraries.md`.

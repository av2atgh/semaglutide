# Where the natural compounds come from

Checked 2026-11-21. URLs below were read from the providers' own pages, not
reconstructed. Sizes are as the provider states them. Everything downloaded
goes to `data/libraries/` (gitignored) and gets a line in
`data/libraries/PROVENANCE.md`.

## Used here

### COCONUT 2 — the broad net (primary screening library)

The union of 63 natural-product collections, monthly snapshot, **CC0** (no
attribution required). November 2026 release:

| file | size | URL |
|---|---|---|
| CSV lite | 191 MB | `https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_csv_lite-11-2026.zip` |
| CSV full | 207.9 MB | `https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_csv-11-2026.zip` |
| SDF 2D lite | 287.6 MB | `https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_sdf_2d_lite-11-2026.zip` |
| SDF 2D full | 691.7 MB | `https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_sdf_2d-11-2026.zip` |
| SDF 3D (not minimised) | 305.3 MB | `https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut_sdf_3d-11-2026.zip` |
| complete SQL dump (incl. revoked entries) | 31.9 GB | `https://coconut.s3.uni-jena.de/prod/downloads/2026-11/coconut-dump-11-2026.sql` |

Snapshots are taken at the end of each month (00:00 CET) and archived in S3;
the SDF/CSV exports hold the active entries only, the SQL dump also the
inactive ones. Cite Chandrasekhar et al., *Nucleic Acids Research* 2024,
[10.1093/nar/gkae1063](https://doi.org/10.1093/nar/gkae1063).

### LOTUS — provenance (which organism makes it)

Structure–organism–reference triples curated on Wikidata, **CC BY 4.0**,
v11 frozen 2026-04-13, [10.5281/zenodo.19360665](https://doi.org/10.5281/zenodo.19360665):

| file | size | URL |
|---|---|---|
| triples (InChIKey, organism, reference) | 20.6 MB | `https://zenodo.org/records/19360665/files/260413_frozen.csv.gz?download=1` |
| metadata: SMILES, formula, mass, NPClassifier/ClassyFire, Open Tree of Life taxonomy, DOIs | 90.3 MB | `https://zenodo.org/records/19360665/files/260413_frozen_metadata.csv.gz?download=1` |

Also, as hierarchical JSON trees (v9, same date,
[10.5281/zenodo.19552627](https://doi.org/10.5281/zenodo.19552627)): a 606.7 MB
biological tree (taxa → their natural products, with SMILES) and a 47.9 MB
NPClassifier chemical tree.

This is what turns a hit into an actionable statement: not "this SMILES scores
well" but "*this species* makes a compound that scores well".

### MiMeDB — the gut (reachability where the L-cells are)

Human microbial metabolome, ~24k metabolites and exposure chemicals, with a
full compound CSV (~44.9 MB) and SDF (~11 MB) at <https://mimedb.org/downloads>
(files dated 2024-03-19). Relevant because the most plausible endogenous-ish
natural GLP-1R ligand is a gut metabolite or a bile acid, present at the right
place at a real concentration.

## Worth pulling if the first screen is thin

| database | content | note |
|---|---|---|
| NPASS | ~30k natural products with species source, quantitative composition, bioactivity and ADME-Tox (2026 NAR update) | `bidd.group/NPASS/download.php` returned 404 on 2026-11-21; find the current path from the 2026 paper |
| CMAUP | ~48k plant metabolites with targets, producing plants and geographic distribution | plant-focused, rich metadata |
| NPAtlas | ~36k microbial natural products (v2024_09) | bacterial/fungal chemotypes absent from plant sets |
| CMNPD | ~31k marine natural products | chemotype diversity |
| IMPPAT 2.0 | 17,967 phytochemicals from 4,010 Indian medicinal plants | regional, well curated |
| KNApSAcK | 10k–58k species–metabolite pairs depending on release | no bulk download |
| FooDB | food constituents | dietary reachability |
| PhytoHub | ~1,200 dietary phytochemicals and their human metabolites | no bulk download; reported unreachable Nov 2026 |
| SuperNatural 3 | large synthetic-accessible natural product set | historically no bulk download |
| ChEMBL (natural-product flag) | measured activities | the source of real actives/inactives for calibration |

## Filtering before docking

`library.load_filtered` standardises (largest fragment, uncharge, sanitise),
dedupes on canonical SMILES, applies the screening window (MW 250–750, clogP
−1…7, HBD ≤ 6, HBA ≤ 12, TPSA ≤ 180, ≤ 12 rotatable bonds, 18–55 heavy atoms)
and attaches Ertl NP-likeness. Expect the ~700k COCONUT entries to drop to the
low hundreds of thousands, which is still 10–100× more than the machine can
dock at useful exhaustiveness: the pharmacophore/shape prefilter in front of
docking is not optional, it is what makes the screen finite.

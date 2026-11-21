#!/usr/bin/env python3
"""Stage 4: screen a compound set against one reference site.

  # non-peptide pocket of the Lilly oral agonist (assay B)
  04_screen.py --target 6XOX --library data/ligands/controls.csv --tag controls_B

  # deep subsite of the semaglutide N-terminus (assay A1)
  04_screen.py --target 7KI0 --subsite A1 --library data/ligands/controls.csv --tag controls_A1

Output: results/screen/<tag>/{scores.csv,top.md,poses.sdf,meta.json}. Candidates
are ranked against the reference interaction fingerprint of the same site, so
the ranking answers "binds the way the reference binds", not "docks with a big
number".
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from semaglutide import interface as IF, ligands as LG, screen as SN
from semaglutide import targets as T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--subsite", default=None, choices=list(IF.PEPTIDE_SUBSITES))
    ap.add_argument("--library", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--num-modes", type=int, default=5)
    ap.add_argument("--cpu", type=int, default=2)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--pad", type=float, default=5.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--nofilter", action="store_true")
    ap.add_argument("--shard", default=None, metavar="i/n",
                    help="dock shard i of n, for parallel workers; the tag gets "
                         "the shard suffix so outputs do not collide")
    ap.add_argument("--drop-poses", action="store_true",
                    help="delete per-ligand pose files, keep only poses.sdf")
    a = ap.parse_args()

    target = T.BY_PDB[a.target.upper()]
    cif = os.path.join(STRUCT, f"{target.pdb}.cif.gz")
    out = os.path.join(ROOT, "results", "screen", a.tag)
    os.makedirs(out, exist_ok=True)
    site = SN.reference_site(target, cif, a.subsite, a.pad, workdir=out)
    rec_pdb = LG.receptor_pdb(target, cif, out)
    lib = a.library if os.path.isabs(a.library) else os.path.join(ROOT, a.library)
    rows = SN.load_rows(lib, a.limit, a.nofilter)
    if a.shard:
        i, n = (int(v) for v in a.shard.split("/"))
        rows = rows[i::n]
        a.tag = f"{a.tag}_{i}-of-{n}"
        out = os.path.join(ROOT, "results", "screen", a.tag)
        os.makedirs(out, exist_ok=True)
        print(f"shard {i}/{n}: {len(rows)} compounds")

    print(f"{target.pdb} site {a.subsite or target.site}: box {site['box']}, "
          f"{site['n_ref_contacts']} reference contacts, "
          f"{len(site['hotspots'])} hotspot bits")
    print(f"screening {len(rows)} compounds (exhaustiveness {a.exhaustiveness}, "
          f"{a.num_modes} modes)")

    df, mols = SN.screen_rows(rec_pdb, site, rows, os.path.join(out, "poses"),
                              tag=a.tag, exhaustiveness=a.exhaustiveness,
                              num_modes=a.num_modes, cpu=a.cpu, seed=a.seed,
                              keep_poses=not a.drop_poses)
    if not len(df):
        raise SystemExit("no results")
    keep = SN.write_outputs(df, mols, site, target, out, a.tag, a.subsite,
                            meta=dict(library=a.library, seed=a.seed,
                                      exhaustiveness=a.exhaustiveness,
                                      num_modes=a.num_modes))
    print(f"\n{len(keep)}/{len(df)} pass the site-faithfulness filter -> {out}")
    cols = [c for c in SN.COLS if c in keep]
    if len(keep):
        print(keep[cols].head(15).to_string(index=False,
                                            float_format=lambda v: f"{v:.2f}"))


if __name__ == "__main__":
    main()

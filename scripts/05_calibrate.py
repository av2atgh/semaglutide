#!/usr/bin/env python3
"""Stage 5: calibrate the assay with property-matched decoys.

Actives are the compounds of a class in the control set (default
agonist_nonpeptide); decoys are drawn from a library pool, matched on MW, clogP,
HBD, HBA, rotatable bonds and formal charge, and required to be topologically
distant (Tanimoto <= 0.35, Morgan r=2). Both sets are screened identically and
ROC AUC / EF1% are reported for the composite and for each component, so the
screen's discrimination is known before it is believed.

  05_calibrate.py --target 6XOX --pool data/libraries/coconut_subset.csv \
      --n-per-active 20 --tag calib_B
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import pandas as pd

from semaglutide import interface as IF, library as LB, ligands as LG, screen as SN
from semaglutide import targets as T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")
COMPONENTS = ("composite", "dG", "rec", "hot", "shape", "pharm", "ligand_efficiency")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--subsite", default=None, choices=list(IF.PEPTIDE_SUBSITES))
    ap.add_argument("--actives", default="data/ligands/controls.csv")
    ap.add_argument("--active-class", default="agonist_nonpeptide")
    ap.add_argument("--pool", required=True, help="library CSV/SMILES to draw decoys from")
    ap.add_argument("--n-per-active", type=int, default=20)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--num-modes", type=int, default=5)
    ap.add_argument("--cpu", type=int, default=2)
    ap.add_argument("--pool-limit", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    target = T.BY_PDB[a.target.upper()]
    cif = os.path.join(STRUCT, f"{target.pdb}.cif.gz")
    out = os.path.join(ROOT, "results", "calibration", a.tag)
    os.makedirs(out, exist_ok=True)

    act = pd.read_csv(os.path.join(ROOT, a.actives))
    act = act[act["klass"] == a.active_class]
    actives = [dict(r, label=1) for _, r in act.iterrows()]
    pool = SN.load_rows(os.path.join(ROOT, a.pool) if not os.path.isabs(a.pool) else a.pool,
                        limit=a.pool_limit)
    decoys = LB.property_decoys(actives, pool, n_per_active=a.n_per_active, seed=a.seed)
    print(f"{len(actives)} actives, {len(decoys)} property-matched decoys")

    site = SN.reference_site(target, cif, a.subsite, workdir=out)
    rec_pdb = LG.receptor_pdb(target, cif, out)
    df, mols = SN.screen_rows(rec_pdb, site, actives + decoys,
                              os.path.join(out, "poses"), tag=a.tag,
                              exhaustiveness=a.exhaustiveness, num_modes=a.num_modes,
                              cpu=a.cpu, seed=a.seed, keep_poses=False)
    if not len(df):
        raise SystemExit("no results")
    df["label"] = df["label"].fillna(0).astype(int)
    SN.write_outputs(df, mols, site, target, out, a.tag, a.subsite)

    stats = {}
    for c in COMPONENTS:
        if c not in df:
            continue
        s = -df[c] if c in ("dG", "ligand_efficiency") else df[c]
        stats[c] = LB.enrichment(df["label"].values, s.values)
    json.dump(stats, open(os.path.join(out, "enrichment.json"), "w"), indent=1)
    print(f"\n{'metric':<20s} {'AUC':>6s} {'EF1%':>6s} {'EF5%':>6s}")
    for c, s in stats.items():
        if "roc_auc" in s:
            print(f"{c:<20s} {s['roc_auc']:6.3f} {s.get('ef_1', float('nan')):6.2f} "
                  f"{s.get('ef_5', float('nan')):6.2f}")
    print("->", out)


if __name__ == "__main__":
    main()

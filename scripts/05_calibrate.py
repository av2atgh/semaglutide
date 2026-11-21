#!/usr/bin/env python3
"""Stage 5: calibrate the assay, so its discrimination is known before use.

Two sources of labels, combinable:

  --labelled  compounds with a measured outcome at this receptor (ChEMBL
              agonist cAMP assays: label 1 for EC50 <= 1 uM, label 0 for
              IC50/EC50 >= 10 uM). Real inactives beat assumed ones.
  --pool      a natural-product library from which property-matched decoys
              are drawn, DUD-E style, matched on MW, clogP, HBD, HBA,
              rotatable bonds and charge, and required to be topologically
              distant (Morgan r=2 Tanimoto <= 0.35) from every active.

Everything is docked and scored identically, then ROC AUC and enrichment
factors are reported for the composite and for each component.

  05_calibrate.py --target 6XOX --labelled data/ligands/chembl_glp1r.csv \
      --pool data/libraries/coconut_screen.csv --n-active 50 --n-inactive 50 \
      --n-per-active 10 --tag calib_B
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd

from semaglutide import interface as IF, library as LB, ligands as LG, screen as SN
from semaglutide import targets as T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")
COMPONENTS = ("composite", "dG", "ligand_efficiency", "rec", "hot", "bit_recall",
              "shape", "pharm")


def spread_sample(df, n, seed=42, by="mw"):
    """Sample n rows spread over a property, not clustered on one series."""
    if len(df) <= n:
        return df
    q = pd.qcut(df[by].rank(method="first"), min(n, 10), labels=False)
    per = max(1, n // (q.nunique() or 1))
    parts = [g.sample(min(len(g), per), random_state=seed) for _, g in df.groupby(q)]
    out = pd.concat(parts)
    if len(out) < n:
        rest = df.drop(out.index)
        out = pd.concat([out, rest.sample(min(len(rest), n - len(out)),
                                          random_state=seed)])
    return out.head(n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--subsite", default=None, choices=list(IF.PEPTIDE_SUBSITES))
    ap.add_argument("--labelled", default="data/ligands/chembl_glp1r.csv")
    ap.add_argument("--pool", default=None)
    ap.add_argument("--n-active", type=int, default=50)
    ap.add_argument("--n-inactive", type=int, default=50)
    ap.add_argument("--n-per-active", type=int, default=10)
    ap.add_argument("--mw-max", type=float, default=900.0)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--num-modes", type=int, default=5)
    ap.add_argument("--cpu", type=int, default=2)
    ap.add_argument("--pool-limit", type=int, default=150000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--shard", default=None, metavar="i/n")
    a = ap.parse_args()

    target = T.BY_PDB[a.target.upper()]
    cif = os.path.join(STRUCT, f"{target.pdb}.cif.gz")
    tag = a.tag
    rows = []

    if a.labelled:
        lab = pd.read_csv(os.path.join(ROOT, a.labelled))
        lab = lab[lab["mw"] <= a.mw_max]
        act = spread_sample(lab[lab["label"] == 1], a.n_active, a.seed)
        ina = spread_sample(lab[lab["label"] == 0], a.n_inactive, a.seed)
        rows += [dict(r) for _, r in pd.concat([act, ina]).iterrows()]
        print(f"labelled: {len(act)} actives, {len(ina)} measured inactives")

    if a.pool and a.n_per_active:
        actives = [r for r in rows if r.get("label") == 1]
        # the library CSV already carries the descriptors the matcher needs, so
        # the pool is loaded without touching RDKit
        pool = SN.load_rows(os.path.join(ROOT, a.pool) if not os.path.isabs(a.pool)
                            else a.pool, limit=a.pool_limit, nofilter=True)
        dec = LB.property_decoys(actives, pool, n_per_active=a.n_per_active,
                                 seed=a.seed)
        for d in dec:
            d["klass"] = "decoy"
        rows += dec
        print(f"decoys: {len(dec)} property-matched from {len(pool)} pool compounds")

    if not rows:
        raise SystemExit("no compounds: pass --labelled and/or --pool")

    out = os.path.join(ROOT, "results", "calibration", tag)
    if a.shard:
        i, n = (int(v) for v in a.shard.split("/"))
        rows = rows[i::n]
        tag = f"{a.tag}_{i}-of-{n}"
        out = os.path.join(ROOT, "results", "calibration", tag)
        print(f"shard {i}/{n}: {len(rows)} compounds")
    os.makedirs(out, exist_ok=True)

    site = SN.reference_site(target, cif, a.subsite, workdir=out)
    rec_pdb = LG.receptor_pdb(target, cif, out)
    df, mols = SN.screen_rows(rec_pdb, site, rows, os.path.join(out, "poses"),
                              tag=tag, exhaustiveness=a.exhaustiveness,
                              num_modes=a.num_modes, cpu=a.cpu, seed=a.seed,
                              keep_poses=False)
    if not len(df):
        raise SystemExit("no results")
    df["label"] = df["label"].fillna(0).astype(int)
    SN.write_outputs(df, mols, site, target, out, tag, a.subsite,
                     meta=dict(labelled=a.labelled, pool=a.pool,
                               n_active=int((df["label"] == 1).sum()),
                               n_inactive=int((df["label"] == 0).sum())))

    stats = {}
    for c in COMPONENTS:
        if c not in df:
            continue
        s = -df[c] if c in ("dG", "ligand_efficiency") else df[c]
        stats[c] = LB.enrichment(df["label"].values, s.values)
    json.dump(stats, open(os.path.join(out, "enrichment.json"), "w"), indent=1)
    print(f"\n{'metric':<18s} {'AUC':>6s} {'EF1%':>6s} {'EF5%':>6s} {'EF10%':>6s}")
    for c, s in stats.items():
        if "roc_auc" in s:
            print(f"{c:<18s} {s['roc_auc']:6.3f} {s.get('ef_1', np.nan):6.2f} "
                  f"{s.get('ef_5', np.nan):6.2f} {s.get('ef_10', np.nan):6.2f}")
    print("->", out)


if __name__ == "__main__":
    main()

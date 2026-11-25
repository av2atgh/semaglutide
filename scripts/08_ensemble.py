#!/usr/bin/env python3
"""Stage 8: rank site B on a receptor ensemble instead of one structure.

The remedy for caveat 5. Two confirmation attempts in 6X1A failed, the second
with a box large enough to rule the box out as the cause: Spearman -0.178 and
mean |ddG| 5.35 kcal/mol at pad 7, with dG still tracking mass at +0.577. With
an adequate box the pocket itself excludes those ligands, so the side chains
of the danuglipron conformation occlude what the orforglipron conformation
opens, and the site B ranking is a property of 6XOX rather than of site B.

A rigid receptor cannot be argued out of that. The standard answer is to score
every compound against several conformations of the same site and rank on the
aggregate, so a compound that only fits one conformation cannot win.

Three members, all human GLP-1R, all active-state:

  6XOX  orforglipron bound, the structure the screen was built on
  6X1A  danuglipron bound, a smaller ligand of the same pocket
  6X18  GLP-1 bound, agonist-active with no small molecule in site B at all

6X18 earns its place by having the pocket in an unliganded active state: a
compound that needs a ligand-induced conformation to score will lose there,
which is the failure mode the ensemble exists to catch.

Two aggregates are reported, and they answer different questions:

  dG_mean   how the compound does on average over the conformations
  dG_worst  the least favourable conformation, the conservative read

Fingerprint recovery is not aggregated. It is defined against a reference
ligand in the same pocket, 6X18 has none, and recovery is not comparable
across structures anyway -- the same reason the counter-screen compares engine
scores only. So the ensemble ranks on dG, and the composite is reported for
6XOX alone, as the provenance of the original ranking.

  08_ensemble.py --tag ens_B
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
#: label -> the results/screen dir holding that member's scores
MEMBERS = {"6XOX": "results/screen/coconut_B",
           "6X1A": "results/screen/ens_B_6X1A",
           "6X18": "results/screen/ens_B_6X18"}
BASE = "6XOX"
#: within-skeleton spread of the composite over recorded stereoisomers; rank
#: moves smaller than this carry no information (see notes/report, sec:calib)
DG_ERRBAR = 0.52
RANK_ERRBAR = 50


def spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3:
        return float("nan")
    return float(np.corrcoef(pd.Series(a[m]).rank(), pd.Series(b[m]).rank())[0, 1])


def load(path, label):
    f = os.path.join(ROOT, path, "scores.csv")
    if not os.path.exists(f):
        raise SystemExit(f"missing ensemble member {label}: {f}")
    df = pd.read_csv(f).drop_duplicates("name").set_index("name")
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="ens_B")
    ap.add_argument("--nplike-only", action="store_true",
                    help="restrict to Ertl NP-likeness >= 1.0, as the leads were")
    a = ap.parse_args()

    out = os.path.join(ROOT, "results", "ensemble", a.tag)
    os.makedirs(out, exist_ok=True)

    frames = {k: load(v, k) for k, v in MEMBERS.items()}
    base = frames[BASE]
    keep = ["smiles", "mw", "np_score", "klass", "composite", "rec"]
    tab = base[[c for c in keep if c in base.columns]].copy()
    tab = tab.rename(columns={"composite": "composite_6XOX", "rec": "rec_6XOX"})
    for k, df in frames.items():
        tab[f"dG_{k}"] = df["dG"].reindex(tab.index)

    cols = [f"dG_{k}" for k in MEMBERS]
    n_all = len(tab)
    tab = tab.dropna(subset=cols)
    print(f"{n_all} compounds in {BASE}; {len(tab)} scored in all "
          f"{len(MEMBERS)} members")
    if a.nplike_only and "np_score" in tab.columns:
        tab = tab[tab.np_score >= 1.0]
        print(f"natural-product-like only: {len(tab)}")

    tab["dG_mean"] = tab[cols].mean(axis=1)
    tab["dG_worst"] = tab[cols].max(axis=1)   # dG is negative; max is weakest
    tab["dG_spread"] = tab[cols].max(axis=1) - tab[cols].min(axis=1)

    tab["rank_6XOX"] = tab[f"dG_{BASE}"].rank().astype(int)
    tab["rank_mean"] = tab["dG_mean"].rank().astype(int)
    tab["rank_worst"] = tab["dG_worst"].rank().astype(int)
    tab["rank_move"] = tab["rank_worst"] - tab["rank_6XOX"]

    tab = tab.sort_values("dG_worst")
    tab.to_csv(os.path.join(out, "ensemble.csv"))

    print("\n=== ENSEMBLE SITE B ===")
    print(f"members: {', '.join(MEMBERS)}")
    print(tab[cols + ["dG_mean", "dG_worst", "dG_spread"]].describe()
          .loc[["mean", "min", "max"]].round(2).to_string())
    print(f"\nconformational spread per compound: median "
          f"{tab.dG_spread.median():.2f}, 90th pct "
          f"{tab.dG_spread.quantile(0.9):.2f} kcal/mol "
          f"(stereoisomer replicate error bar {DG_ERRBAR:.2f})")
    for k in MEMBERS:
        if k == BASE:
            continue
        print(f"Spearman {BASE} vs {k}: "
              f"{spearman(tab[f'dG_{BASE}'], tab[f'dG_{k}']):+.3f}")
    print(f"Spearman {BASE} vs ensemble worst-case: "
          f"{spearman(tab[f'dG_{BASE}'], tab.dG_worst):+.3f}")
    print(f"Spearman {BASE} vs ensemble mean: "
          f"{spearman(tab[f'dG_{BASE}'], tab.dG_mean):+.3f}")

    top = tab.head(25)
    show = ["dG_6XOX", "dG_6X1A", "dG_6X18", "dG_worst", "dG_spread",
            "rank_6XOX", "rank_move"]
    print("\ntop 25 on worst-case dG:")
    print(top[[c for c in show if c in top.columns]].round(2).to_string())

    was = set(tab.nsmallest(25, f"dG_{BASE}").index)
    now = set(top.index)
    print(f"\nof the 25 best in {BASE} alone, {len(was & now)} survive into "
          f"the worst-case top 25")
    print("dropped:", sorted(was - now))
    print("promoted:", sorted(now - was))

    json.dump(dict(tag=a.tag, members=MEMBERS, base=BASE,
                   n_scored_all=int(len(tab)),
                   nplike_only=bool(a.nplike_only),
                   spread_median=round(float(tab.dG_spread.median()), 2),
                   spearman_base_worst=round(
                       spearman(tab[f"dG_{BASE}"], tab.dG_worst), 3),
                   survivors_top25=int(len(was & now))),
              open(os.path.join(out, "meta.json"), "w"), indent=1)
    print(f"\nwrote {out}/ensemble.csv")


if __name__ == "__main__":
    main()

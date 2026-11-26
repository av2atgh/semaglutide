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

Three structures were docked, but only two of them form the ensemble, and the
reason is a control that should have been run before the first confirmation
attempt. Each reference compound was docked into all three:

                 6XOX      6X1A      6X18
  orforglipron  -14.27    +5.56     -11.43
  danuglipron    -9.96   -13.09      -9.87

Orforglipron cannot be placed in 6X1A at all. A positive score is a failed
dock, the same failure mode as the 79 library compounds that fail there, and
it is the compound that defines this site. Danuglipron is the mirror image:
-13.09 with 0.81 fingerprint recovery in its own structure, -9.96 in 6XOX.

So 6XOX and 6X1A are not two views of one pocket. They are two conformational
states, and each reference compound is excluded from the other's. Scoring
leads on the worst case over both would reject them for failing a bar
orforglipron itself fails, and because the 6X1A failures are large, the
worst-case-of-three ranking correlates +0.823 with 6X1A alone and only +0.343
with 6XOX: it would quietly replace the question with "which compounds fit the
danuglipron conformation".

The ensemble is therefore the two structures in which the orforglipron pocket
is open:

  6XOX  orforglipron bound, the structure the screen was built on
  6X18  GLP-1 bound, agonist-active with no small molecule in site B at all

6X18 earns its place by having the pocket in an unliganded active state: a
compound that needs a ligand-induced conformation to score will lose there,
which is the failure mode the ensemble exists to catch. 6X1A is still docked
and still reported, but as a conformational-accessibility flag per compound,
not as a term in the ranking.

This also settles what the two failed confirmations in 6X1A meant. They were
not a defect in the assay. They were the correct answer to a question that
should not have been asked of it.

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
           "6X18": "results/screen/ens_B_6X18"}
#: docked and reported, but not ranked on: orforglipron fails to dock here
FLAG_ONLY = {"6X1A": "results/screen/ens_B_6X1A"}
BASE = "6XOX"
#: a positive engine score is a failed placement, not a weak affinity
FAIL_DG = 0.0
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
    flags = {k: load(v, k) for k, v in FLAG_ONLY.items()}
    base = frames[BASE]
    keep = ["smiles", "mw", "np_score", "klass", "composite", "rec"]
    tab = base[[c for c in keep if c in base.columns]].copy()
    tab = tab.rename(columns={"composite": "composite_6XOX", "rec": "rec_6XOX"})
    for k, df in frames.items():
        tab[f"dG_{k}"] = df["dG"].reindex(tab.index)
    for k, df in flags.items():
        tab[f"dG_{k}"] = df["dG"].reindex(tab.index)
        tab[f"fits_{k}"] = tab[f"dG_{k}"] < FAIL_DG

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
    print(f"ranked on: {', '.join(MEMBERS)}")
    print(f"flag only: {', '.join(FLAG_ONLY)} "
          f"(orforglipron does not dock there; not part of the ranking)")
    for k in FLAG_ONLY:
        c = f"dG_{k}"
        if c in tab.columns:
            nf = int((tab[c] >= FAIL_DG).sum())
            print(f"  {k}: {nf} of {len(tab)} compounds cannot be placed "
                  f"({100 * nf / max(len(tab), 1):.0f}%), as orforglipron "
                  f"cannot")
    print(tab[cols + ["dG_mean", "dG_worst", "dG_spread"]].describe()
          .loc[["mean", "min", "max"]].round(2).to_string())
    print(f"\nconformational spread per compound: median "
          f"{tab.dG_spread.median():.2f}, 90th pct "
          f"{tab.dG_spread.quantile(0.9):.2f} kcal/mol "
          f"(stereoisomer replicate error bar {DG_ERRBAR:.2f})")
    for k in list(MEMBERS) + list(FLAG_ONLY):
        if k == BASE:
            continue
        note = "  (flag only)" if k in FLAG_ONLY else ""
        print(f"Spearman {BASE} vs {k}: "
              f"{spearman(tab[f'dG_{BASE}'], tab[f'dG_{k}']):+.3f}{note}")
    print(f"Spearman {BASE} vs ensemble worst-case: "
          f"{spearman(tab[f'dG_{BASE}'], tab.dG_worst):+.3f}")
    print(f"Spearman {BASE} vs ensemble mean: "
          f"{spearman(tab[f'dG_{BASE}'], tab.dG_mean):+.3f}")

    top = tab.head(25)
    show = ["dG_6XOX", "dG_6X18", "dG_worst", "dG_spread", "rank_6XOX",
            "rank_move", "dG_6X1A", "fits_6X1A"]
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
                   survivors_top25=int(len(was & now)),
                   flag_only=FLAG_ONLY,
                   reference_control=dict(
                       orforglipron={"6XOX": -14.27, "6X1A": 5.56, "6X18": -11.43},
                       danuglipron={"6XOX": -9.96, "6X1A": -13.09, "6X18": -9.87}),
                   n_cannot_place_6X1A=int(
                       (tab["dG_6X1A"] >= FAIL_DG).sum())
                   if "dG_6X1A" in tab.columns else None),
              open(os.path.join(out, "meta.json"), "w"), indent=1)
    print(f"\nwrote {out}/ensemble.csv")


if __name__ == "__main__":
    main()

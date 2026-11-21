#!/usr/bin/env python3
"""Merge sharded screen or calibration results.

The composite is a within-run z-score, so it must be recomputed over the union
of the shards, not averaged across them. Enrichment is likewise only meaningful
on the merged set.

  15_merge.py --dirs 'results/screen/coconut_B_*-of-3' --out results/screen/coconut_B
"""

import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd

from semaglutide import library as LB, score as SC, screen as SN

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
COMPONENTS = ("composite", "dG", "ligand_efficiency", "rec", "hot", "bit_recall",
              "shape", "pharm")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dirs", required=True, help="glob of shard directories")
    ap.add_argument("--out", required=True)
    ap.add_argument("--top", type=int, default=50)
    a = ap.parse_args()

    pat = a.dirs if os.path.isabs(a.dirs) else os.path.join(ROOT, a.dirs)
    dirs = sorted(d for d in glob.glob(pat) if os.path.exists(os.path.join(d, "scores.csv")))
    if not dirs:
        raise SystemExit(f"no shard directories with scores.csv match {pat}")
    frames, metas = [], []
    for d in dirs:
        frames.append(pd.read_csv(os.path.join(d, "scores.csv")))
        mp = os.path.join(d, "meta.json")
        if os.path.exists(mp):
            metas.append(json.load(open(mp)))
    df = pd.concat(frames, ignore_index=True).drop_duplicates(subset="name")
    df["composite"] = SC.composite(df)
    keep, _ = SC.apply_filters(df)
    keep = keep.sort_values("composite", ascending=False)

    out = a.out if os.path.isabs(a.out) else os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    df.sort_values("composite", ascending=False).to_csv(
        os.path.join(out, "scores.csv"), index=False)

    stats = {}
    if "label" in df and df["label"].notna().any():
        lab = df["label"].fillna(0).astype(int)
        for c in COMPONENTS:
            if c not in df:
                continue
            s = -df[c] if c in ("dG", "ligand_efficiency") else df[c]
            stats[c] = LB.enrichment(lab.values, s.values)
        json.dump(stats, open(os.path.join(out, "enrichment.json"), "w"), indent=1)

    cols = [c for c in SN.COLS if c in keep]
    with open(os.path.join(out, "top.md"), "w") as fh:
        fh.write(f"# merged: {len(dirs)} shards, {len(df)} compounds, "
                 f"{len(keep)} passing\n\n")
        if metas:
            fh.write(f"- target {metas[0].get('target')}, "
                     f"subsite {metas[0].get('subsite')}, "
                     f"hotspot bits {len(metas[0].get('hotspots', []))}\n")
        fh.write(f"- composite weights: {SC.COMPOSITE_W}\n\n")
        if stats:
            fh.write("| metric | ROC AUC | EF1% | EF5% | EF10% |\n|---|---|---|---|---|\n")
            for c, s in stats.items():
                if "roc_auc" in s:
                    fh.write(f"| {c} | {s['roc_auc']:.3f} | {s.get('ef_1', np.nan):.2f} "
                             f"| {s.get('ef_5', np.nan):.2f} "
                             f"| {s.get('ef_10', np.nan):.2f} |\n")
            fh.write("\n")
        fh.write(keep[cols].head(a.top).to_markdown(index=False, floatfmt=".2f"))
        fh.write("\n")
    json.dump({"shards": [os.path.relpath(d, ROOT) for d in dirs],
               "n_compounds": int(len(df)), "n_pass": int(len(keep)),
               "meta": metas[0] if metas else None},
              open(os.path.join(out, "meta.json"), "w"), indent=1, default=float)
    print(f"{len(dirs)} shards, {len(df)} compounds, {len(keep)} pass -> {out}")
    if stats:
        for c, s in stats.items():
            if "roc_auc" in s:
                print(f"  {c:<18s} AUC {s['roc_auc']:.3f}  EF1% {s.get('ef_1', np.nan):.2f}")
    print(keep[cols].head(15).to_string(index=False, float_format=lambda v: f"{v:.2f}"))


if __name__ == "__main__":
    main()

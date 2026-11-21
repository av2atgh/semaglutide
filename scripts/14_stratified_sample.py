#!/usr/bin/env python3
"""A chemotype-stratified sample of the screening set.

The semaglutide subsites have no small-molecule reference ligand, so there is
no 2D similarity query to prefilter with; the sample has to cover natural
product chemical space instead of chasing a known chemotype. Sampling is
stratified over NPClassifier superclass with a per-class cap, which keeps the
28k-member diterpenoid class from swamping the rest, and within a class the
compounds with the highest NP-likeness are taken first.

  14_stratified_sample.py --n 15000 --out data/libraries/coconut_strat15k.csv
"""

import argparse
import json
import os

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default="data/libraries/coconut_screen.csv")
    ap.add_argument("--out", default="data/libraries/coconut_strat.csv")
    ap.add_argument("--n", type=int, default=15000)
    ap.add_argument("--by", default="np_classifier_superclass")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--rank", default="np_score",
                    help="within a class, take the highest of this column")
    a = ap.parse_args()

    src = a.input if os.path.isabs(a.input) else os.path.join(ROOT, a.input)
    df = pd.read_csv(src)
    df[a.by] = df[a.by].fillna("unclassified")
    classes = df[a.by].value_counts()
    # a cap that fills the quota: raise it until the classes sum to n
    cap, lo, hi = 0, 1, int(classes.max())
    while lo <= hi:
        mid = (lo + hi) // 2
        if classes.clip(upper=mid).sum() >= a.n:
            cap, hi = mid, mid - 1
        else:
            lo = mid + 1
    cap = cap or int(classes.max())

    parts = []
    for cls, grp in df.groupby(a.by):
        k = min(len(grp), cap)
        g = grp.sort_values(a.rank, ascending=False).head(k)
        parts.append(g)
    out = pd.concat(parts).sample(frac=1.0, random_state=a.seed).head(a.n)
    dest = a.out if os.path.isabs(a.out) else os.path.join(ROOT, a.out)
    out.to_csv(dest, index=False)
    meta = {"input": a.input, "n_requested": a.n, "n_written": int(len(out)),
            "stratify_by": a.by, "per_class_cap": int(cap), "rank_by": a.rank,
            "classes": out[a.by].value_counts().head(30).to_dict()}
    json.dump(meta, open(dest.replace(".csv", "_meta.json"), "w"), indent=1)
    print(f"{len(df)} -> {len(out)} compounds, {out[a.by].nunique()} classes, "
          f"cap {cap}/class")
    print(out[a.by].value_counts().head(12).to_string())
    print("->", dest)


if __name__ == "__main__":
    main()

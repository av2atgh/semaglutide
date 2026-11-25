#!/usr/bin/env python3
"""Merge the statepref shards and report the calibration over the full set.

Each shard of stage 7 writes a statepref.csv for its own i::n slice of the
compounds and reports the discrimination on that slice alone, which is half
the labels and too few to read. This concatenates the shards and reports once.

The decision rule is the one applied in calibration: a term enters the score
only if it discriminates measured actives from measured inactives. Shape
overlap at AUC 0.536 and hotspot recall at 0.620 were dropped on that rule;
dG at 0.836 and fingerprint recovery at 0.747 were kept.

  18_statepref_report.py --dirs 'results/statepref/statepref_*-of-2' \
      --out results/statepref/statepref
"""

import argparse
import glob
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd

from semaglutide.library import enrichment

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
#: a term must clear this to enter the composite; hotspot recall at 0.620 did not
AUC_BAR = 0.70


def spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3:
        return float("nan")
    return float(np.corrcoef(pd.Series(a[m]).rank(), pd.Series(b[m]).rank())[0, 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dirs", required=True, help="glob of shard directories")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    pat = a.dirs if os.path.isabs(a.dirs) else os.path.join(ROOT, a.dirs)
    dirs = sorted(d for d in glob.glob(pat) if os.path.isdir(d))
    if not dirs:
        raise SystemExit(f"no shard directories match {pat}")
    frames, metas = [], []
    for d in dirs:
        f = os.path.join(d, "statepref.csv")
        if not os.path.exists(f):
            print(f"  {os.path.basename(d)}: no statepref.csv, skipped")
            continue
        frames.append(pd.read_csv(f))
        mf = os.path.join(d, "meta.json")
        if os.path.exists(mf):
            metas.append(json.load(open(mf)))
        print(f"  {os.path.basename(d)}: {len(frames[-1])} rows")
    if not frames:
        raise SystemExit("no shard produced a statepref.csv")

    df = pd.concat(frames, ignore_index=True).drop_duplicates("name")
    out = a.out if os.path.isabs(a.out) else os.path.join(ROOT, a.out)
    os.makedirs(out, exist_ok=True)
    df.to_csv(os.path.join(out, "statepref.csv"), index=False)

    base = metas[0] if metas else {}
    lines = []

    def emit(s=""):
        print(s)
        lines.append(s)

    emit("=== STATEPREF, ALL SHARDS ===")
    emit(f"shards merged: {len(frames)}; compounds: {len(df)}")
    if base:
        emit(f"active {base.get('active')} truncated to "
             f"{base.get('common_residues')} residues "
             f"{base.get('residue_range')}; inactive "
             f"{', '.join(base.get('inactive', []))}")
        emit(f"site B contact residues absent from all three: "
             f"{base.get('contacts_lost')}")
        emit(f"construct point mutations in range: "
             f"{base.get('construct_mismatches')}")
        emit(f"label MW match, mean |dMW|: {base.get('mw_match_mean_abs')} Da")
    emit()

    lab = df[df.label.isin([0, 1])].dropna(subset=["statepref"])
    verdict = "not evaluated"
    if len(lab) and lab.label.nunique() == 2:
        ago = lab[lab.label == 1]
        inv = lab[lab.label == 0]
        stats = enrichment(lab.label.values, lab.statepref.values)
        auc = stats.get("roc_auc", float("nan"))
        emit(f"agonists {len(ago)}, inverse agonists {len(inv)}")
        emit(f"mean statepref: agonists {ago.statepref.mean():+.2f} "
             f"(sd {ago.statepref.std():.2f}), inverse agonists "
             f"{inv.statepref.mean():+.2f} (sd {inv.statepref.std():.2f}) kcal/mol")
        emit(f"positive statepref = prefers the active conformation")
        emit(f"ROC AUC (statepref separates agonists from inverse agonists): "
             f"{auc:.3f}")
        emit(f"EF 10%: {stats.get('ef_10', float('nan')):.2f}")
        emit()
        emit("controls")
        emit(f"  statepref vs MW, Spearman: {spearman(lab.statepref, lab.mw):+.3f}")
        for c in [c for c in df.columns if c.startswith("dG_")]:
            emit(f"  {c} vs MW, Spearman: {spearman(lab[c], lab.mw):+.3f}")
        emit()
        verdict = ("KEEP" if auc >= AUC_BAR else "DROP")
        emit(f"decision at the {AUC_BAR:.2f} bar: {verdict} the state-preference "
             f"term")
        if verdict == "DROP":
            emit("  The term ranks at or near chance, like shape overlap and "
                 "hotspot recall before it. It does not enter the composite "
                 "and no lead is promoted or demoted on it.")
        else:
            emit("  The term discriminates measured agonists from measured "
                 "inverse agonists and can be read on the leads.")
        emit()

    leads = df[df.label == -1].dropna(subset=["statepref"]).sort_values(
        "statepref", ascending=False)
    if len(leads):
        cols = [c for c in ("statepref", "dG_6XOX", "dG_5VEW", "dG_5VEX",
                            "dG_inactive") if c in leads.columns]
        emit(f"leads by state preference ({len(leads)} of them), "
             f"most active-preferring first:")
        emit(leads.set_index("name")[cols].round(2).to_string())
        emit()
        if len(lab) and lab.label.nunique() == 2:
            ago = lab[lab.label == 1]
            above = int((leads.statepref > ago.statepref.mean()).sum())
            emit(f"leads whose state preference exceeds the mean measured "
                 f"agonist: {above} of {len(leads)}")

    rep = os.path.join(out, "report.txt")
    open(rep, "w").write("\n".join(lines) + "\n")
    json.dump(dict(n=len(df), verdict=verdict, auc_bar=AUC_BAR,
                   shards=len(frames), source=base),
              open(os.path.join(out, "meta.json"), "w"), indent=1)
    print(f"\nwrote {out}/statepref.csv and {rep}")


if __name__ == "__main__":
    main()

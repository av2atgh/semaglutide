#!/usr/bin/env python3
"""Merge the statepref shards and report the calibration over the full set.

Each shard of stage 7 writes a statepref.csv for its own i::n slice of the
compounds and reports the discrimination on that slice alone, which is half
the labels and too few to read. This concatenates the shards and reports once.

The decision rule is the one applied in calibration, and it is a rule about
increment, not about standalone discrimination: a term enters the score only
if it adds to what the score already has. Shape overlap at AUC 0.536 and
hotspot recall at 0.620 were dropped on that rule; dG at 0.836 and fingerprint
recovery at 0.747 were kept.

The distinction matters here. A state preference is built from two dG values,
so it inherits most of dG's discrimination for free and clears any standalone
bar without carrying new information. What is reported is therefore the AUC of
the term alone, the AUC of dG alone, and the AUC of the term with dG
regressed out of it -- the last being the one the decision turns on.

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
#: a term must clear this *after* dG is regressed out of it; hotspot recall
#: cleared 0.620 standalone and was still dropped
AUC_BAR = 0.70
#: and it must improve the combined score by at least this much to be worth a
#: term; smaller than this is inside the noise of a 100-compound label set
MIN_AUC_GAIN = 0.02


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
        y = lab.label.values
        dg = -lab[f"dG_{base.get('active', '6XOX')}"].values
        spf = lab.statepref.values
        ok = np.isfinite(dg) & np.isfinite(spf)
        auc_dg = enrichment(y[ok], dg[ok]).get("roc_auc", float("nan"))
        resid = spf[ok] - np.polyval(np.polyfit(dg[ok], spf[ok], 1), dg[ok])
        auc_res = enrichment(y[ok], resid).get("roc_auc", float("nan"))

        def z(v):
            return (v - v.mean()) / v.std()

        auc_both = enrichment(y[ok], z(dg[ok]) + z(spf[ok])).get(
            "roc_auc", float("nan"))
        gain = auc_both - auc_dg
        emit(f"agonists {len(ago)}, inverse agonists {len(inv)}")
        emit(f"mean statepref: agonists {ago.statepref.mean():+.2f} "
             f"(sd {ago.statepref.std():.2f}), inverse agonists "
             f"{inv.statepref.mean():+.2f} (sd {inv.statepref.std():.2f}) kcal/mol")
        emit(f"positive statepref = prefers the active conformation")
        emit(f"ROC AUC (statepref separates agonists from inverse agonists): "
             f"{auc:.3f}")
        emit(f"EF 10%: {stats.get('ef_10', float('nan')):.2f}")
        emit()
        emit("is it more than dG in a different coat?")
        emit(f"  AUC, dG in the truncated active structure alone: {auc_dg:.3f}")
        emit(f"  AUC, statepref alone                           : {auc:.3f}")
        emit(f"  AUC, statepref with dG regressed out           : {auc_res:.3f}")
        emit(f"  AUC, dG and statepref together                 : {auc_both:.3f}")
        emit(f"  Pearson dG vs statepref: "
             f"{np.corrcoef(dg[ok], spf[ok])[0, 1]:+.3f}")
        emit()
        emit("controls")
        emit(f"  statepref vs MW, Spearman: {spearman(lab.statepref, lab.mw):+.3f}")
        for c in [c for c in df.columns if c.startswith("dG_")]:
            emit(f"  {c} vs MW, Spearman: {spearman(lab[c], lab.mw):+.3f}")
        emit()
        verdict = ("KEEP" if (auc_res >= AUC_BAR and gain >= MIN_AUC_GAIN)
                   else "DROP")
        emit(f"decision: {verdict} the state-preference term as a scoring term")
        emit(f"  bar: residual AUC >= {AUC_BAR:.2f} and combined gain >= "
             f"{MIN_AUC_GAIN:.2f}; measured {auc_res:.3f} and {gain:+.3f}")
        if verdict == "DROP":
            emit("  The term discriminates on its own, but only by being dG in "
                 "a different coat. With dG regressed out it lands in the band "
                 "that disqualified shape overlap and hotspot recall, and "
                 "adding it to dG moves the combined AUC by less than the "
                 "noise of a 100-compound label set. It does not enter the "
                 "composite and no lead is reranked on it.")
            emit("  That is itself a result about the pocket rather than about "
                 "the term. A compound scores well in site B because the "
                 "pocket is open, and it is open only in the active "
                 "conformation, which the inactive TM bundle collapses. State "
                 "preference and affinity at this site are not two "
                 "measurements; they are one.")
        else:
            emit("  The term adds discrimination that dG does not already "
                 "carry, and can be read on the leads.")
        emit()
        emit("what it does NOT settle: caveat 1 stands. Preferring the active "
             "conformation is necessary for an agonist and not sufficient, and "
             "a term that is redundant with affinity cannot separate an "
             "agonist from a tight-binding antagonist.")
        emit()

    leads = df[df.label == -1].dropna(subset=["statepref"]).sort_values(
        "statepref", ascending=False).copy()
    # the replicate bar for this quantity, measured where the lead list records
    # the same skeleton as more than one stereoisomer
    leads["skeleton"] = leads.name.str.replace(r"\.\d+$", "", regex=True)
    spreads = [g.statepref.max() - g.statepref.min()
               for _, g in leads.groupby("skeleton") if len(g) > 1]
    if len(leads):
        cols = [c for c in ("statepref", "dG_6XOX", "dG_5VEW", "dG_5VEX",
                            "dG_inactive") if c in leads.columns]
        emit(f"leads by state preference ({len(leads)} of them), "
             f"most active-preferring first:")
        emit(leads.set_index("name")[cols].round(2).to_string())
        emit()
        if spreads:
            bar = float(np.max(spreads))
            emit(f"replicate bar from {len(spreads)} duplicated skeletons: "
                 f"median {np.median(spreads):.2f}, max {bar:.2f} kcal/mol. "
                 f"A state preference smaller than that is not a measurement.")
            emit(f"  prefer the active state beyond the bar: "
                 f"{sorted(leads[leads.statepref > bar].name)}")
            emit(f"  prefer the INACTIVE state beyond the bar: "
                 f"{sorted(leads[leads.statepref < -bar].name)}")
            emit(f"  indistinguishable from no preference: "
                 f"{int((leads.statepref.abs() <= bar).sum())} of {len(leads)}")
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

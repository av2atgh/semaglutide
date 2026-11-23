#!/usr/bin/env python3
"""Stage 17: build a source-directed screening set from the hits' own organisms.

The logic of the main screen runs library -> hits. This runs the other way:

    hits -> source organisms -> everything those organisms make -> screen again

The point is that the first screen sampled each source genus through a
property window built for absorbable compounds, and that window removes
lipophilic donor-rich polyphenols, which is what the genus mostly makes. Both
canonical Morus Diels-Alder adducts, kuwanon G and mulberrofuran G, were
excluded that way, mulberrofuran G by 0.10 of a log unit in clogP. Rather
than relax the window over all 738k compounds, which would mostly add
unabsorbable compounds from organisms nobody has implicated, it is relaxed
only for the organisms the screen itself nominated.

Compounds come from LOTUS, which is the file that carries the organism link.
Only the bounds smina actually needs are applied: a size range, one component,
no net charge. clogP, HBD, TPSA and rotatable bonds are deliberately not
capped.

  17_build_source_set.py --genera Morus Ephedra Vepris Cassipourea \
      Corynanthe Pipestela Jaspis
"""

import argparse
import csv
import gzip
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from rdkit import Chem

from semaglutide import library as LB

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
LOTUS = os.path.join(ROOT, "data", "libraries",
                     "lotus_260413_frozen_metadata.csv.gz")
# the genera behind the site B leads, from results/screen/coconut_B/provenance.json
DEFAULT_GENERA = ["Morus", "Ephedra", "Vepris", "Oriciopsis", "Cassipourea",
                  "Corynanthe", "Pipestela", "Jaspis"]
# wide enough for a dimeric polyphenol, bounded by what docking can search
SIZE = dict(mw=(250.0, 1000.0), heavy=(18, 72))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genera", nargs="*", default=DEFAULT_GENERA)
    ap.add_argument("--lotus", default=LOTUS)
    ap.add_argument("--out", default="data/libraries/source_screen.csv")
    ap.add_argument("--keep-glycosides", action="store_true",
                    help="glycosides are kept by default; this flag is a no-op "
                         "kept for symmetry with the main library build")
    a = ap.parse_args()

    genera = set(a.genera)
    print(f"genera: {', '.join(sorted(genera))}")

    # smiles -> the organisms it has been recorded from
    smiles_org = defaultdict(set)
    seen_rows = 0
    with gzip.open(a.lotus, "rt") as fh:
        for row in csv.DictReader(fh):
            if (row.get("organism_taxonomy_08genus") or "").strip() not in genera:
                continue
            smi = (row.get("structure_smiles") or "").strip()
            if not smi:
                continue
            seen_rows += 1
            org = (row.get("organism_name") or "").strip()
            if org:
                smiles_org[smi].add(org)
            else:
                smiles_org[smi]
    print(f"{seen_rows} LOTUS records, {len(smiles_org)} distinct SMILES")

    out, seen_can, dropped = [], {}, defaultdict(int)
    for smi, orgs in smiles_org.items():
        mol = LB.standardize(Chem.MolFromSmiles(smi))
        if mol is None:
            dropped["unparseable"] += 1
            continue
        if Chem.GetFormalCharge(mol) != 0:
            dropped["charged"] += 1
            continue
        p = LB.properties(mol)
        if not (SIZE["mw"][0] <= p["mw"] <= SIZE["mw"][1]):
            dropped["size_mw"] += 1
            continue
        if not (SIZE["heavy"][0] <= p["heavy"] <= SIZE["heavy"][1]):
            dropped["size_heavy"] += 1
            continue
        can = Chem.MolToSmiles(mol)
        if can in seen_can:
            seen_can[can]["organisms"] |= orgs
            dropped["duplicate"] += 1
            continue
        rec = dict(name="", smiles=can, organisms=set(orgs),
                   np_score=LB.np_likeness(mol), **p)
        seen_can[can] = rec
        out.append(rec)

    for i, r in enumerate(out):
        r["name"] = f"SRC{i:05d}"
        r["organisms"] = "; ".join(sorted(r["organisms"])[:6])

    dest = a.out if os.path.isabs(a.out) else os.path.join(ROOT, a.out)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    cols = ["name", "smiles", "organisms", "mw", "clogp", "hbd", "hba", "tpsa",
            "rotb", "rings", "heavy", "csp3", "stereo", "formal_charge",
            "np_score"]
    with open(dest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in out:
            w.writerow(r)

    # how many of these would the main screen's window have thrown away?
    excluded = sum(1 for r in out if not LB.passes(r, dict(
        mw=(250, 950), clogp=(-1.0, 7.0), hbd=(0, 6), hba=(0, 12),
        tpsa=(0, 200), rotb=(0, 14), heavy=(18, 68))))
    meta = dict(genera=sorted(genera), lotus=os.path.basename(a.lotus),
                size_bounds=SIZE, records=seen_rows,
                distinct_smiles=len(smiles_org), kept=len(out),
                dropped=dict(dropped),
                excluded_by_main_window=excluded)
    json.dump(meta, open(dest.replace(".csv", "_meta.json"), "w"), indent=1)

    print(f"kept {len(out)} compounds -> {dest}")
    for k, v in sorted(dropped.items()):
        print(f"  dropped {k}: {v}")
    print(f"of these, {excluded} ({100*excluded/max(len(out),1):.0f}%) would have "
          f"been removed by the main screen's property window")


if __name__ == "__main__":
    main()

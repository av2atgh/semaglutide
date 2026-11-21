#!/usr/bin/env python3
"""Stage 1 of the library funnel: COCONUT -> a dockable screening set.

COCONUT ships its own descriptors, so the window is applied by streaming the
CSV, with no chemistry toolkit in the loop; RDKit standardisation is left to
the later stages that actually need a molecule. Glycosides and sugar-bearing
compounds are dropped by default: they score well on polar contacts and cannot
reach a transmembrane pocket in vivo.

  11_build_screening_set.py --out data/libraries/coconut_screen.csv
  11_build_screening_set.py --keep-glycosides --mw 200 900 --tag wide
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DEFAULT_IN = os.path.join(ROOT, "data", "libraries", "coconut",
                          "coconut_csv_lite-11-2026.csv")

USE = ["identifier", "canonical_smiles", "standard_inchi_key", "name",
       "molecular_weight", "alogp", "topological_polar_surface_area",
       "rotatable_bond_count", "hydrogen_bond_acceptors", "hydrogen_bond_donors",
       "heavy_atom_count", "formal_charge", "fractioncsp3",
       "number_of_minimal_rings", "aromatic_rings_count", "qed_drug_likeliness",
       "contains_sugar", "np_likeness", "murcko_framework",
       "np_classifier_pathway", "np_classifier_superclass", "np_classifier_class",
       "np_classifier_is_glycoside", "annotation_level"]

RENAME = {"identifier": "name", "canonical_smiles": "smiles",
          "molecular_weight": "mw", "alogp": "clogp",
          "topological_polar_surface_area": "tpsa",
          "rotatable_bond_count": "rotb", "hydrogen_bond_acceptors": "hba",
          "hydrogen_bond_donors": "hbd", "heavy_atom_count": "heavy",
          "number_of_minimal_rings": "rings", "np_likeness": "np_score",
          "name": "common_name"}


def truthy(s):
    return s.astype(str).str.lower().isin(["true", "1", "t", "yes"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=DEFAULT_IN)
    ap.add_argument("--out", default=os.path.join(ROOT, "data", "libraries",
                                                  "coconut_screen.csv"))
    ap.add_argument("--mw", type=float, nargs=2, default=(250, 750))
    ap.add_argument("--clogp", type=float, nargs=2, default=(-1.0, 7.0))
    ap.add_argument("--tpsa-max", type=float, default=180.0)
    ap.add_argument("--rotb-max", type=int, default=12)
    ap.add_argument("--hbd-max", type=int, default=6)
    ap.add_argument("--hba-max", type=int, default=12)
    ap.add_argument("--heavy", type=int, nargs=2, default=(18, 55))
    ap.add_argument("--rings-min", type=int, default=1)
    ap.add_argument("--keep-glycosides", action="store_true")
    ap.add_argument("--keep-charged", action="store_true")
    ap.add_argument("--chunk", type=int, default=100_000)
    a = ap.parse_args()

    funnel = {"read": 0}
    seen, keep = set(), []
    for chunk in pd.read_csv(a.input, usecols=USE, chunksize=a.chunk,
                             low_memory=False):
        funnel["read"] += len(chunk)
        d = chunk.rename(columns=RENAME)
        for c in ("mw", "clogp", "tpsa", "rotb", "hba", "hbd", "heavy", "rings",
                  "formal_charge", "np_score", "qed_drug_likeliness"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
        m = d["smiles"].notna() & d["mw"].between(*a.mw) & d["clogp"].between(*a.clogp)
        m &= d["tpsa"] <= a.tpsa_max
        m &= d["rotb"] <= a.rotb_max
        m &= d["hbd"] <= a.hbd_max
        m &= d["hba"] <= a.hba_max
        m &= d["heavy"].between(*a.heavy)
        m &= d["rings"] >= a.rings_min
        if not a.keep_glycosides:
            m &= ~truthy(d["np_classifier_is_glycoside"]) & ~truthy(d["contains_sugar"])
        if not a.keep_charged:
            m &= d["formal_charge"].fillna(0) == 0
        # single-component only: salts and mixtures are not dockable as such
        m &= ~d["smiles"].astype(str).str.contains(r"\.", regex=True)
        d = d[m]
        d = d[~d["standard_inchi_key"].isin(seen)]
        d = d.drop_duplicates(subset="standard_inchi_key")
        seen.update(d["standard_inchi_key"])
        keep.append(d)
        print(f"  read {funnel['read']:>8d}  kept {sum(len(k) for k in keep):>7d}",
              flush=True)

    df = pd.concat(keep, ignore_index=True)
    funnel["kept"] = len(df)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    df.to_csv(a.out, index=False)

    meta = {
        "input": os.path.relpath(a.input, ROOT), "output": os.path.relpath(a.out, ROOT),
        "filters": {"mw": list(a.mw), "clogp": list(a.clogp), "tpsa_max": a.tpsa_max,
                    "rotb_max": a.rotb_max, "hbd_max": a.hbd_max, "hba_max": a.hba_max,
                    "heavy": list(a.heavy), "rings_min": a.rings_min,
                    "glycosides_dropped": not a.keep_glycosides,
                    "charged_dropped": not a.keep_charged,
                    "multicomponent_dropped": True},
        "funnel": funnel,
        "pathways": df["np_classifier_pathway"].value_counts().head(20).to_dict(),
        "superclasses": df["np_classifier_superclass"].value_counts().head(20).to_dict(),
        "np_score": {"mean": float(df["np_score"].mean()),
                     "median": float(df["np_score"].median())},
    }
    with open(a.out.replace(".csv", "_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(f"\n{funnel['read']} COCONUT entries -> {funnel['kept']} dockable "
          f"({100*funnel['kept']/max(funnel['read'],1):.1f}%)")
    print(df["np_classifier_pathway"].value_counts().head(10).to_string())
    print("->", a.out)


if __name__ == "__main__":
    main()

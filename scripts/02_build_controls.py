#!/usr/bin/env python3
"""Resolve data/ligands/controls.tsv to structures via PubChem.

Writes data/ligands/controls.csv (name, class, note, cid, smiles, properties).
Names that PubChem cannot resolve are reported and left out, never guessed.
"""

import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from rdkit import Chem

from semaglutide.library import np_likeness, properties, standardize

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SRC = os.path.join(ROOT, "data", "ligands", "controls.tsv")
OUT = os.path.join(ROOT, "data", "ligands", "controls.csv")
PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"


def pubchem(name):
    q = urllib.parse.quote(name)
    for prop in ("ConnectivitySMILES", "CanonicalSMILES", "IsomericSMILES"):
        url = f"{PUG}/compound/name/{q}/property/{prop}/JSON"
        try:
            with urllib.request.urlopen(url, timeout=30) as fh:
                d = json.load(fh)["PropertyTable"]["Properties"][0]
            return d["CID"], d[prop]
        except Exception:
            continue
    return None, None


def main():
    rows, missing = [], []
    with open(SRC) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            name, cls = parts[0], parts[1]
            note = parts[2] if len(parts) > 2 else ""
            cid, smi = pubchem(name)
            time.sleep(0.25)  # PubChem rate limit
            mol = standardize(Chem.MolFromSmiles(smi)) if smi else None
            if mol is None:
                missing.append(name)
                print(f"  unresolved: {name}")
                continue
            rec = dict(name=name, klass=cls, note=note, cid=cid,
                       smiles=Chem.MolToSmiles(mol), **properties(mol))
            rec["np_score"] = np_likeness(mol)
            rows.append(rec)
            print(f"  {name:28s} CID {cid:>9} MW {rec['mw']:7.1f} NP {rec['np_score']:+.2f}")
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\n{len(rows)} resolved -> {OUT}")
    if missing:
        print(f"{len(missing)} unresolved: {', '.join(missing)}")


if __name__ == "__main__":
    main()

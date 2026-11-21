#!/usr/bin/env python3
"""Measured GLP-1R small-molecule actives and inactives from ChEMBL.

Property-matched decoys assume the library is inactive; ChEMBL gives compounds
that were actually assayed against the receptor, which is a far better
calibration set. Peptides are dropped: the question is what a small molecule
can do.

Writes data/ligands/chembl_glp1r.csv with label 1 (<= potency_active nM) and
label 0 (>= potency_inactive nM), plus the raw records as a sidecar JSON.
"""

import argparse
import json
import os
import sys
import urllib.request

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import pandas as pd
from rdkit import Chem, RDLogger

from semaglutide.library import np_likeness, properties, standardize

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
API = "https://www.ebi.ac.uk/chembl/api/data"
TARGET = "CHEMBL1784"          # human glucagon-like peptide 1 receptor
PEPTIDE_SMARTS = Chem.MolFromSmarts("[NX3][CX4H1,CX4H2][CX3](=O)[NX3]")
TYPES = ("EC50", "IC50", "Ki", "Kd", "AC50")
#: a 39.5k-compound PubChem qHTS of GLP-1R *inverse agonists* in inhibition
#: mode. Its hits are not agonists and its site is unknown, so it is written to
#: a separate file instead of entering the calibration set.
HTS_ASSAYS = {"CHEMBL2114788"}
AGONIST_WORDS = ("camp", "activation", "agonist", "cre", "stimulation")
BINDING_WORDS = ("displacement", "radioligand", "binding of", "exendin(9-39)",
                 "[125i]", "competition")


def assay_mode(desc, kind):
    d = (desc or "").lower()
    if any(w in d for w in BINDING_WORDS):
        return "binding"
    if any(w in d for w in AGONIST_WORDS):
        return "agonist_camp"
    return "other"


def fetch_activities(target, limit=1000, max_pages=200):
    recs, url = [], (f"{API}/activity.json?target_chembl_id={target}"
                     f"&limit={limit}&offset=0")
    for _ in range(max_pages):
        with urllib.request.urlopen(url, timeout=60) as fh:
            d = json.load(fh)
        recs += d["activities"]
        nxt = d["page_meta"].get("next")
        print(f"  {len(recs)} activity records", flush=True)
        if not nxt:
            break
        url = "https://www.ebi.ac.uk" + nxt
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default=TARGET)
    ap.add_argument("--potency-active", type=float, default=1000.0, help="nM")
    ap.add_argument("--potency-inactive", type=float, default=10000.0, help="nM")
    ap.add_argument("--max-peptide-bonds", type=int, default=2)
    ap.add_argument("--out", default="data/ligands/chembl_glp1r.csv")
    ap.add_argument("--include-hts", action="store_true",
                    help="also take the qHTS inverse-agonist screen")
    a = ap.parse_args()

    recs = fetch_activities(a.target)
    json.dump(recs, open(os.path.join(ROOT, "data", "ligands",
                                      "chembl_glp1r_raw.json"), "w"))

    best = {}
    include_hts = a.include_hts
    for r in recs:
        smi, val = r.get("canonical_smiles"), r.get("standard_value")
        if not smi or val is None or r.get("standard_units") != "nM":
            continue
        if r.get("standard_type") not in TYPES:
            continue
        if r.get("assay_chembl_id") in HTS_ASSAYS and not include_hts:
            continue
        rel = r.get("standard_relation") or "="
        val = float(val)
        key = r["molecule_chembl_id"]
        cur = best.get(key)
        # keep the most potent credible measurement per molecule
        if cur is None or val < cur["value"]:
            best[key] = dict(chembl_id=key, smiles=smi, value=val, relation=rel,
                             kind=r["standard_type"], assay=r.get("assay_chembl_id"),
                             assay_type=r.get("assay_type"),
                             description=(r.get("assay_description") or "")[:200],
                             mode=assay_mode(r.get("assay_description"),
                                             r["standard_type"]))

    rows, dropped = [], {"unparsable": 0, "peptide": 0, "ambiguous": 0}
    for v in best.values():
        mol = standardize(Chem.MolFromSmiles(v["smiles"]))
        if mol is None:
            dropped["unparsable"] += 1
            continue
        if len(mol.GetSubstructMatches(PEPTIDE_SMARTS)) > a.max_peptide_bonds:
            dropped["peptide"] += 1
            continue
        if v["value"] <= a.potency_active and v["relation"] in ("=", "<", "<="):
            label = 1
        elif v["value"] >= a.potency_inactive and v["relation"] in ("=", ">", ">="):
            label = 0
        else:
            dropped["ambiguous"] += 1
            continue
        p = properties(mol)
        rows.append(dict(name=v["chembl_id"], smiles=Chem.MolToSmiles(mol),
                         label=label, klass="chembl_active" if label else "chembl_inactive",
                         potency_nM=v["value"], kind=v["kind"], relation=v["relation"],
                         assay=v["assay"], assay_type=v["assay_type"],
                         mode=v["mode"], description=v["description"],
                         np_score=np_likeness(mol), **p))

    df = pd.DataFrame(rows)
    out = os.path.join(ROOT, a.out)
    df.to_csv(out, index=False)
    print(f"\n{len(recs)} records -> {len(best)} molecules -> {len(df)} labelled")
    print(f"  actives (<= {a.potency_active:.0f} nM): {(df['label']==1).sum()}")
    print(f"  inactives (>= {a.potency_inactive:.0f} nM): {(df['label']==0).sum()}")
    print(f"  dropped: {dropped}")
    if len(df):
        print(f"  MW {df['mw'].min():.0f}-{df['mw'].max():.0f}, "
              f"assay types {sorted(set(df['assay_type'].dropna()))}")
        print(df.groupby(["label", "mode"])["kind"].value_counts().to_string())
    print("->", out)


if __name__ == "__main__":
    main()

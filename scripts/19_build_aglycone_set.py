#!/usr/bin/env python3
"""Stage 19: build a deglycosylated screening library.

The main screen never saw a single glycoside. Not one was down-ranked: the
dockable window removed them all, and `np_classifier_is_glycoside` is False
for all 381,232 rows of data/libraries/coconut_screen.csv. Glycosides are a
large fraction of recorded natural products and they fail the window on size
and rotatable bonds, both of which the sugar contributes rather than the
scaffold.

That is the wrong way round for this question. In an organism the glycoside is
frequently the storage or transport form; the sugar is cleaved by gut and
tissue glycosidases, and what reaches a receptor is the aglycone. Ginsenosides
and saponins are the clearest cases. So the screen has been blind not to an
unpromising chemotype but to the scaffolds underneath an abundant one, and
those scaffolds land at 450-700 Da, which is the band where site B has signal
and where the library is otherwise thin.

This reads the raw COCONUT archive, selects the entries COCONUT marks as
sugar-containing, cleaves the glycosidic bonds, and keeps the aglycones that
fall inside the dockable window and are not already in the screening set.

Cleavage is deliberately conservative. Only O-glycosidic bonds to a ring sugar
are cut, which is the common case and the one that is chemically unambiguous:

  a ring of 5 or 6 atoms, exactly one of them oxygen and the rest sp3
  non-aromatic carbon, carrying at least two exocyclic oxygens, with an
  anomeric carbon bonded both to the ring oxygen and to an exocyclic oxygen

The bond from that anomeric carbon to the exocyclic oxygen is broken and the
oxygen stays with the aglycone as a hydroxyl, which is what a glycosidase
does. C-glycosides are left alone: their C-C bond is not hydrolysed in vivo
and cutting it would invent a compound nobody is exposed to. Linear sugars are
left alone too, because the cleavage point is not well defined without
deciding where the chain ends. Both are counted and reported rather than
silently dropped.

An aglycone is kept only if it differs from its parent, is one fragment, is
charge neutral, falls in the dockable window, and is not already a canonical
SMILES in the screening set -- the point is chemistry the screen has not seen.

  19_build_aglycone_set.py --out data/libraries/aglycone_screen.csv
"""

import argparse
import csv
import io
import json
import os
import sys
import zipfile
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from rdkit import Chem, RDLogger

from semaglutide import library as LB

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RAW = os.path.join(ROOT, "data", "libraries", "coconut_csv_lite-11-2026.zip")
SCREEN = os.path.join(ROOT, "data", "libraries", "coconut_screen.csv")
#: the window the docking stages need; same as the main screen
WINDOW = dict(mw=(250.0, 950.0), heavy=(18, 68), rotb=(0, 14))
MAX_CUTS = 8


def ring_sugars(mol):
    """Indices of rings that look like a pyranose or furanose."""
    out = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) not in (5, 6):
            continue
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if any(a.GetIsAromatic() for a in atoms):
            continue
        oxy = [a for a in atoms if a.GetSymbol() == "O"]
        car = [a for a in atoms if a.GetSymbol() == "C"]
        if len(oxy) != 1 or len(car) != len(ring) - 1:
            continue
        if any(a.GetHybridization() != Chem.HybridizationType.SP3 for a in car):
            continue
        # exocyclic oxygens on the ring carbons: a sugar carries several
        exo = 0
        for a in car:
            for nb in a.GetNeighbors():
                if nb.GetIdx() not in ring and nb.GetSymbol() == "O":
                    exo += 1
        if exo >= 2:
            out.append((tuple(ring), oxy[0].GetIdx()))
    return out


def glycosidic_bonds(mol):
    """(anomeric C, exocyclic O) bonds joining a ring sugar to anything else."""
    cuts = []
    for ring, ring_o in ring_sugars(mol):
        for i in ring:
            a = mol.GetAtomWithIdx(i)
            if a.GetSymbol() != "C":
                continue
            if not any(nb.GetIdx() == ring_o for nb in a.GetNeighbors()):
                continue          # not bonded to the ring oxygen
            for nb in a.GetNeighbors():
                if nb.GetIdx() in ring or nb.GetSymbol() != "O":
                    continue
                # the exocyclic oxygen must lead somewhere, not be a bare OH
                others = [x for x in nb.GetNeighbors() if x.GetIdx() != i]
                if not others:
                    continue
                # and not into another sugar ring's interior
                cuts.append((i, nb.GetIdx()))
    return cuts


def strip_sugars(mol, stats):
    """Cleave O-glycosidic bonds until no ring sugar is attached."""
    cuts_made = 0
    for _ in range(MAX_CUTS):
        cuts = glycosidic_bonds(mol)
        if not cuts:
            break
        c, o = cuts[0]
        em = Chem.RWMol(mol)
        em.RemoveBond(c, o)
        # the oxygen keeps its hydrogen and stays with the aglycone
        em.GetAtomWithIdx(o).SetNoImplicit(False)
        em.GetAtomWithIdx(o).SetNumExplicitHs(1)
        em.GetAtomWithIdx(c).SetNoImplicit(False)
        em.GetAtomWithIdx(c).SetNumExplicitHs(
            em.GetAtomWithIdx(c).GetNumExplicitHs() + 1)
        try:
            nxt = em.GetMol()
            Chem.SanitizeMol(nxt)
        except Exception:
            stats["sanitize_failed"] += 1
            return None, cuts_made
        frags = Chem.GetMolFrags(nxt, asMols=True, sanitizeFrags=True)
        # keep the heaviest fragment that is not itself a lone sugar
        cand = sorted(frags, key=lambda m: -m.GetNumHeavyAtoms())
        keep = None
        for f in cand:
            if not ring_sugars(f) or f.GetNumHeavyAtoms() > 20:
                keep = f
                break
        if keep is None:
            stats["all_fragments_sugar"] += 1
            return None, cuts_made
        mol = keep
        cuts_made += 1
    return mol, cuts_made


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=RAW)
    ap.add_argument("--screen", default=SCREEN)
    ap.add_argument("--out", default="data/libraries/aglycone_screen.csv")
    ap.add_argument("--limit", type=int, default=None,
                    help="stop after this many sugar-containing rows (testing)")
    a = ap.parse_args()

    print("loading the screening set's canonical SMILES, to exclude what the "
          "screen already has ...", flush=True)
    known = set()
    with open(a.screen, newline="") as fh:
        for row in csv.DictReader(fh):
            known.add(row["smiles"])
    print(f"  {len(known)} already screened", flush=True)

    stats = Counter()
    classes = Counter()
    out, seen = [], {}
    zf = zipfile.ZipFile(a.raw)
    member = [n for n in zf.namelist() if n.endswith(".csv")][0]
    with zf.open(member) as raw:
        rd = csv.DictReader(io.TextIOWrapper(raw, "utf-8", errors="replace"))
        for n, row in enumerate(rd):
            stats["rows"] += 1
            sugar = any((row.get(k) or "").strip().lower() == "true"
                        for k in ("contains_sugar", "contains_ring_sugars",
                                  "contains_linear_sugars"))
            glyco = (row.get("np_classifier_is_glycoside") or "").strip().lower() == "true"
            if not (sugar or glyco):
                continue
            stats["sugar_rows"] += 1
            if a.limit and stats["sugar_rows"] > a.limit:
                break
            if stats["sugar_rows"] % 20000 == 0:
                print(f"  {stats['sugar_rows']} sugar rows, {len(out)} aglycones",
                      flush=True)
            smi = (row.get("canonical_smiles") or "").strip()
            if not smi:
                stats["no_smiles"] += 1
                continue
            parent = LB.standardize(Chem.MolFromSmiles(smi))
            if parent is None:
                stats["unparseable"] += 1
                continue
            if not ring_sugars(parent):
                # linear-sugar or C-glycoside only; not cleaved here
                stats["no_ring_sugar"] += 1
                continue
            ag, cuts = strip_sugars(parent, stats)
            if ag is None:
                continue
            if cuts == 0:
                stats["no_cleavable_bond"] += 1
                continue
            ag = LB.standardize(ag)
            if ag is None:
                stats["aglycone_unparseable"] += 1
                continue
            if Chem.GetFormalCharge(ag) != 0:
                stats["charged"] += 1
                continue
            can = Chem.MolToSmiles(ag)
            if can == Chem.MolToSmiles(parent):
                stats["unchanged"] += 1
                continue
            p = LB.properties(ag)
            if not (WINDOW["mw"][0] <= p["mw"] <= WINDOW["mw"][1]):
                stats["out_of_window_mw"] += 1
                continue
            if not (WINDOW["heavy"][0] <= p["heavy"] <= WINDOW["heavy"][1]):
                stats["out_of_window_heavy"] += 1
                continue
            if p["rotb"] > WINDOW["rotb"][1]:
                stats["out_of_window_rotb"] += 1
                continue
            if can in known:
                stats["already_screened"] += 1
                continue
            if can in seen:
                seen[can]["parents"] += 1
                stats["duplicate_aglycone"] += 1
                continue
            rec = dict(name="", smiles=can, parent_smiles=Chem.MolToSmiles(parent),
                       # COCONUT names sometimes carry embedded newlines, which
                       # are legal inside a quoted CSV field but make wc -l and
                       # every eyeball count of the file wrong
                       parent_name=" ".join(
                           (row.get("name") or "").split())[:80],
                       parent_id=(row.get("identifier") or "").strip(),
                       parent_mw=round(float(row.get("molecular_weight") or 0), 1),
                       cuts=cuts, parents=1,
                       np_classifier_class=(row.get("np_classifier_class") or "").strip(),
                       np_score=LB.np_likeness(ag), **p)
            seen[can] = rec
            out.append(rec)
            classes[rec["np_classifier_class"] or "unclassified"] += 1

    for i, r in enumerate(out):
        r["name"] = f"AGL{i:06d}"

    dest = a.out if os.path.isabs(a.out) else os.path.join(ROOT, a.out)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    cols = ["name", "smiles", "parent_smiles", "parent_name", "parent_id",
            "parent_mw", "cuts", "parents", "np_classifier_class", "np_score",
            "mw", "clogp", "hbd", "hba", "tpsa", "rotb", "rings", "heavy",
            "csp3", "stereo", "formal_charge"]
    with open(dest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in out:
            w.writerow(r)

    import numpy as np
    mws = np.array([r["mw"] for r in out]) if out else np.array([0.0])
    meta = dict(raw=os.path.basename(a.raw), kept=len(out),
                stats=dict(stats), window=WINDOW,
                mw_quartiles=[round(float(x), 1)
                              for x in np.percentile(mws, [0, 25, 50, 75, 100])],
                in_450_700=int(((mws >= 450) & (mws <= 700)).sum()),
                nplike=int(sum(1 for r in out if r["np_score"] >= 1.0)),
                top_classes=classes.most_common(15))
    json.dump(meta, open(dest.replace(".csv", "_meta.json"), "w"), indent=1)

    print(f"\nkept {len(out)} aglycones -> {dest}")
    for k, v in sorted(stats.items()):
        print(f"  {k}: {v}")
    print(f"MW quartiles: {meta['mw_quartiles']}")
    print(f"in the 450-700 Da band: {meta['in_450_700']}")
    print(f"NP-like (Ertl >= 1.0): {meta['nplike']}")
    print("commonest parent classes:")
    for k, v in classes.most_common(10):
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()

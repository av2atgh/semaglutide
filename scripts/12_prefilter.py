#!/usr/bin/env python3
"""Stage 2 of the library funnel: make the screen finite, without docking.

Docking 3.7x10^5 compounds at useful exhaustiveness is ~10^3 machine-hours, so
the library has to be narrowed by something cheaper that is still about the
reference pose, not about molecular weight.

  tier 1  (all compounds, ~1 ms each) topological 3-point pharmacophore
          (Gobbi) and Morgan similarity to the reference ligands, taking the
          maximum over references. Chemotype-agnostic enough to survive the
          jump from a synthetic agonist to a plant metabolite.
  tier 2  (top of tier 1, ~0.5 s each) conformers aligned onto the reference
          pose with Open3DAlign, scored in the receptor frame: shape Tanimoto,
          pharmacophore-feature overlap and a clash count against the
          receptor. This is a pose hypothesis without a docking run.

  12_prefilter.py --target 6XOX --library data/libraries/coconut_screen.csv \
      --tier1-keep 20000 --tier2-keep 3000 --tag coconut_B

Output: data/libraries/prefilter_<tag>/{tier1.csv,tier2.csv,meta.json}; tier2.csv
is the input for 04_screen.py.
"""

import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, rdFingerprintGenerator, rdMolAlign
from rdkit.Chem.Pharm2D import Generate, Gobbi_Pharm2D

from semaglutide import ligands as LG, screen as SN, score as SC
from semaglutide import targets as T

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def ref_fps(mols):
    p2d = [Generate.Gen2DFingerprint(m, Gobbi_Pharm2D.factory) for m in mols]
    mor = [MORGAN.GetFingerprint(m) for m in mols]
    return p2d, mor


def tier1(df, p2d_ref, mor_ref, keep, report_every=20000):
    t0, rows = time.time(), []
    for i, (name, smi) in enumerate(zip(df["name"].values, df["smiles"].values)):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            p = Generate.Gen2DFingerprint(mol, Gobbi_Pharm2D.factory)
        except Exception:
            continue
        m = MORGAN.GetFingerprint(mol)
        sp = max(DataStructs.BulkTanimotoSimilarity(p, p2d_ref))
        sm = max(DataStructs.BulkTanimotoSimilarity(m, mor_ref))
        rows.append((i, sp, sm))
        if (i + 1) % report_every == 0:
            el = time.time() - t0
            print(f"  tier1 {i+1}/{len(df)}  {el:.0f}s  "
                  f"({1000*el/(i+1):.1f} ms/cmpd)", flush=True)
    s = pd.DataFrame(rows, columns=["idx", "pharm2d_sim", "morgan_sim"])
    s["tier1"] = s["pharm2d_sim"] + 0.5 * s["morgan_sim"]
    s = s.sort_values("tier1", ascending=False).head(keep)
    out = df.iloc[s["idx"].values].copy()
    for c in ("pharm2d_sim", "morgan_sim", "tier1"):
        out[c] = s[c].values
    return out


def tier2(df, ref_mol, ref_feats, rec, keep, n_conf=10, seed=42, report_every=250):
    """Align conformers onto the reference pose and score them in place."""
    t0, rows, skipped = time.time(), [], 0
    ref_mmff = AllChem.MMFFGetMoleculeProperties(ref_mol)
    for i, (name, smi) in enumerate(zip(df["name"].values, df["smiles"].values)):
        # No single compound may end the stage. RDKit can abort inside its C++
        # optimisers rather than return a failure, and this loop runs unattended
        # for sixteen hours at a stretch, so everything per-compound is caught
        # and counted here.
        try:
            mol = LG.prepare_3d(smi, name=str(name), n_conf=n_conf, seed=seed)
        except Exception:
            mol = None
        if mol is None:
            skipped += 1
            continue
        try:
            props = AllChem.MMFFGetMoleculeProperties(mol)
            algs = rdMolAlign.GetO3AForProbeConfs(mol, ref_mol, numThreads=1,
                                                  prbPyMMFFMolProperties=props,
                                                  refPyMMFFMolProperties=ref_mmff)
        except Exception:
            continue
        best = None
        for cid, alg in enumerate(algs):
            try:
                o3a_score = alg.Align()
                one = mol
                sh = SC.shape_sim_conf(one, ref_mol, cid)
                ph = SC.pharm_overlap(ref_feats, SC.features(one, conf_id=cid))
                cl = SC.clashes(rec, LG.mol_to_atoms(one, conf_id=cid))
            except Exception:
                continue
            sc = sh + ph - 0.05 * cl
            if best is None or sc > best["align_score"]:
                best = dict(name=name, smiles=smi, conf=cid, o3a=o3a_score,
                            shape_pre=sh, pharm_pre=ph, clashes_pre=cl,
                            align_score=sc)
        if best:
            rows.append(best)
        if (i + 1) % report_every == 0:
            el = time.time() - t0
            print(f"  tier2 {i+1}/{len(df)}  {el:.0f}s  "
                  f"({el/(i+1):.2f} s/cmpd)", flush=True)
    if skipped:
        print(f"  tier2: {skipped} compounds skipped (no usable conformer)",
              flush=True)
    s = pd.DataFrame(rows)
    if not len(s):
        return s
    s = s.sort_values("align_score", ascending=False).head(keep)
    extra = df.set_index("name")
    for c in ("mw", "clogp", "np_score", "np_classifier_pathway",
              "np_classifier_superclass", "pharm2d_sim", "morgan_sim"):
        if c in extra:
            s[c] = s["name"].map(extra[c])
    return s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="6XOX")
    ap.add_argument("--subsite", default=None,
                    help="peptide subsite (A1/A2/A3). The reference pose is then "
                         "the peptide segment itself and tier 1 is skipped: a 2D "
                         "similarity query against a peptide fragment would rank "
                         "peptides, not pocket fillers")
    ap.add_argument("--second-ref", default="6X1A",
                    help="additional reference ligand for tier-1 similarity")
    ap.add_argument("--library", default="data/libraries/coconut_screen.csv")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--tier1-keep", type=int, default=20000)
    ap.add_argument("--tier2-keep", type=int, default=3000)
    ap.add_argument("--n-conf", type=int, default=10)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--skip-tier1", action="store_true")
    ap.add_argument("--tier1-only", action="store_true")
    ap.add_argument("--shard", default=None, metavar="i/n",
                    help="run tier 2 on shard i of n, for parallel workers; "
                         "writes tier2_i-of-n.csv")
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    out = os.path.join(ROOT, "data", "libraries", f"prefilter_{a.tag}")
    os.makedirs(out, exist_ok=True)
    target = T.BY_PDB[a.target.upper()]
    cif = os.path.join(STRUCT, f"{target.pdb}.cif.gz")
    site = SN.reference_site(target, cif, subsite=a.subsite, workdir=out)
    if a.subsite:
        ref_mol, refs = site["ref_mol"], []
        if ref_mol is None:
            raise SystemExit(f"no reference pose for {target.pdb} subsite {a.subsite}")
    else:
        ref_mol, _ = LG.reference_ligand_mol(target, cif, out)
        refs = [ref_mol]
        if a.second_ref:
            t2 = T.BY_PDB[a.second_ref.upper()]
            refs.append(LG.reference_ligand_mol(
                t2, os.path.join(STRUCT, f"{t2.pdb}.cif.gz"), out)[0])

    lib = a.library if os.path.isabs(a.library) else os.path.join(ROOT, a.library)
    df = pd.read_csv(lib)
    if a.limit:
        df = df.head(a.limit)
    print(f"{len(df)} compounds, reference pose "
          f"{ref_mol.GetProp('_Name')}"
          + (f", tier-1 queries {[m.GetProp('_Name') for m in refs]}" if refs else ""))

    t1_path = os.path.join(out, "tier1.csv")
    if a.subsite:
        t1 = df
        print(f"subsite {a.subsite}: tier 1 skipped, {len(t1)} compounds go to tier 2")
    elif a.skip_tier1 and os.path.exists(t1_path):
        t1 = pd.read_csv(t1_path)
    else:
        p2d, mor = ref_fps(refs)
        t1 = tier1(df, p2d, mor, a.tier1_keep)
        t1.to_csv(t1_path, index=False)
    if "pharm2d_sim" in t1:
        print(f"tier 1: {len(t1)} kept, pharm2d_sim "
              f"{t1['pharm2d_sim'].min():.3f}-{t1['pharm2d_sim'].max():.3f}")

    if a.tier1_only:
        print("tier1 only, stopping")
        return

    suffix = ""
    if a.shard:
        i, n = (int(v) for v in a.shard.split("/"))
        t1 = t1.iloc[i::n].copy()
        suffix = f"_{i}-of-{n}"
        print(f"shard {i}/{n}: {len(t1)} compounds")

    t2 = tier2(t1, ref_mol, site["ref_feats"], site["rec"], a.tier2_keep,
               n_conf=a.n_conf, seed=a.seed)
    t2.to_csv(os.path.join(out, f"tier2{suffix}.csv"), index=False)
    json.dump({"target": target.pdb, "subsite": a.subsite,
               "second_ref": None if a.subsite else a.second_ref,
               "library": a.library, "n_library": int(len(df)),
               "tier1_keep": int(len(t1)), "tier2_keep": int(len(t2)),
               "n_conf": a.n_conf, "seed": a.seed},
              open(os.path.join(out, "meta.json"), "w"), indent=1)
    print(f"tier 2: {len(t2)} kept -> {os.path.join(out, f'tier2{suffix}.csv')}")
    if len(t2):
        cols = [c for c in ("name", "shape_pre", "pharm_pre", "clashes_pre",
                            "align_score", "np_classifier_superclass") if c in t2]
        print(t2[cols].head(15).to_string(index=False))


if __name__ == "__main__":
    main()

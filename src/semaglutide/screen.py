"""Screening core shared by the screen, calibration and selectivity scripts."""

from __future__ import annotations

import json
import os

import pandas as pd
from rdkit import Chem, RDLogger

from . import dock, interface as IF, library as LB, ligands as LG, score as SC

RDLogger.DisableLog("rdApp.*")

COLS = ["name", "klass", "dG", "ligand_efficiency", "rec", "hot", "shape",
        "pharm", "mw", "np_score", "composite"]


def reference_site(target, cif_path, subsite=None, pad=5.0, workdir="."):
    """Reference fingerprint, hotspot bits, box and reference mol for a site."""
    rec, lig = IF.split_target(target, cif_path)
    ref_mol = ref_feats = None
    if subsite:
        lo, hi = IF.PEPTIDE_SUBSITES[subsite]
        m = (lig.group == "ATOM") & (lig.seq >= lo) & (lig.seq <= hi)
        if m.sum() == 0:
            raise ValueError(f"{target.pdb} has no subsite {subsite}")
        lig = lig.select(m)
        # the peptide segment itself is the reference pose for this subsite
        try:
            ref_mol = LG.peptide_fragment_mol(target, cif_path, lo, hi, workdir)
            ref_feats = SC.features(ref_mol)
        except Exception as exc:
            print(f"  peptide reference unavailable ({exc}); "
                  f"shape and pharmacophore will be undefined")
    elif not target.ref_ligand.startswith("chain:"):
        ref_mol, _ = LG.reference_ligand_mol(target, cif_path, workdir)
        ref_feats = SC.features(ref_mol)
    arom = LG.aromatic_mask(ref_mol) if ref_mol is not None else None
    cs = IF.interactions(rec, lig, lig_aromatic_mask=arom)
    return dict(rec=rec, ref_fp=IF.fingerprint(cs), hotspots=IF.hotspot_bits(cs),
                box=IF.ligand_box(lig, pad=pad), n_ref_contacts=len(cs),
                ref_mol=ref_mol, ref_feats=ref_feats,
                ref_contacts=[c.residue for c in cs])


def load_rows(path, limit=None, nofilter=False):
    """Compound records (name, smiles, ...) from a CSV or a SMILES library."""
    if str(path).endswith(".csv"):
        df = pd.read_csv(path)
        col = "smiles" if "smiles" in df else df.columns[0]
        rows = []
        for i, r in df.iterrows():
            d = dict(r)
            d["smiles"] = d[col]
            d["name"] = str(d.get("name", f"lig{i}"))
            if not nofilter:
                mol = Chem.MolFromSmiles(d["smiles"])
                if mol is None or not LB.passes(LB.properties(mol)):
                    continue
            rows.append(d)
        return rows[:limit] if limit else rows
    return LB.load_filtered(path, limit=limit)


def screen_rows(rec_pdb, site, rows, posedir, tag="dock", exhaustiveness=8,
                num_modes=5, cpu=2, seed=42, verbose=True, keep_poses=True):
    """Dock and score every record; returns (DataFrame, best pose mols)."""
    out, mols = [], []
    for i, r in enumerate(rows):
        name = str(r.get("name", f"lig{i}"))
        mol = LG.prepare_3d(r["smiles"], name=name, seed=seed)
        if mol is None:
            if verbose:
                print(f"  [{i+1}/{len(rows)}] {name}: embedding failed")
            continue
        res = dock.dock_many(rec_pdb, [mol], site["box"]["center"], site["box"]["size"],
                             posedir, prefix=tag, exhaustiveness=exhaustiveness,
                             num_modes=num_modes, seed=seed, cpu=cpu)
        if not res or not res[0][2]:
            if verbose:
                print(f"  [{i+1}/{len(rows)}] {name}: no pose")
            continue
        _, sdf_path, poses = res[0]
        best, _ = SC.best_pose_rows(name, poses, site["rec"], site["ref_fp"],
                                    site["hotspots"], site["ref_mol"], site["ref_feats"])
        if best is None:
            continue
        heavy = Chem.RemoveHs(mol)
        SC.add_properties(best, heavy)
        best["np_score"] = r.get("np_score", LB.np_likeness(heavy))
        best["klass"] = r.get("klass", r.get("label", ""))
        best["smiles"] = r["smiles"]
        if "label" in r:
            best["label"] = r["label"]
        best["pose_file"] = sdf_path
        out.append(best)
        bm = poses[best["pose"]][0]
        bm.SetProp("_Name", name)
        for k in ("dG", "rec", "hot", "shape", "pharm"):
            if best.get(k) is not None and best[k] == best[k]:
                bm.SetProp(k, f"{best[k]:.3f}")
        mols.append(bm)
        if not keep_poses and os.path.exists(sdf_path):
            os.unlink(sdf_path)
        if verbose:
            print(f"  [{i+1}/{len(rows)}] {name:28.28s} dG {best['dG']:7.2f}  "
                  f"rec {best['rec']:.2f} hot {best['hot']:.2f} "
                  f"shape {best['shape']:.2f} pharm {best['pharm']:.2f}")
    df = pd.DataFrame(out)
    if len(df):
        df["contacts"] = df["contacts"].apply(lambda c: ";".join(c))
        df["composite"] = SC.composite(df)
    return df, mols


def write_outputs(df, mols, site, target, outdir, tag, subsite=None, meta=None):
    os.makedirs(outdir, exist_ok=True)
    keep, _ = SC.apply_filters(df)
    keep = keep.sort_values("composite", ascending=False)
    df.sort_values("composite", ascending=False).to_csv(
        os.path.join(outdir, "scores.csv"), index=False)
    LG.write_sdf(mols, os.path.join(outdir, "poses.sdf"))
    cols = [c for c in COLS if c in keep]
    with open(os.path.join(outdir, "top.md"), "w") as fh:
        fh.write(f"# {tag}: {target.pdb} {target.name}, site {subsite or target.site}\n\n")
        fh.write(f"- reference contacts: {', '.join(site['ref_contacts'])}\n")
        fh.write(f"- hotspot bits: {', '.join(site['hotspots'])}\n")
        fh.write(f"- box: {site['box']}\n")
        fh.write(f"- {len(df)} docked, {len(keep)} pass (hotspot recall >= "
                 f"{SC.HOT_RECALL_MIN}, no clashes)\n")
        fh.write(f"- composite weights: {SC.COMPOSITE_W}\n\n")
        if len(keep):
            fh.write(keep[cols].head(25).to_markdown(index=False, floatfmt=".2f"))
        fh.write("\n")
    m = dict(target=target.pdb, subsite=subsite, tag=tag, n_docked=int(len(df)),
             n_pass=int(len(keep)), box=site["box"], hotspots=site["hotspots"],
             composite_weights=SC.COMPOSITE_W)
    m.update(meta or {})
    json.dump(m, open(os.path.join(outdir, "meta.json"), "w"), indent=1, default=float)
    return keep

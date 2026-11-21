"""Pose scoring: does the pose bind the way the reference ligand binds?

Four in-place measures (no realignment -- poses and reference are already in
the receptor frame):

  dG        engine score (kcal/mol), affinity proxy
  rec       weighted recovery of the reference interaction fingerprint
  hot       recall of the reference hotspot bits (hard filter, not just a score)
  shape     1 - ShapeTanimotoDist to the reference pose
  pharm     fraction of reference pharmacophore features matched within tol

The composite is a mean of within-run z-scores, so it is a ranking device and
carries no energy units. Weights live in COMPOSITE_W and are reported with any
ranking produced by this module.
"""

from __future__ import annotations

import os

import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import ChemicalFeatures, Descriptors, rdShapeHelpers

from . import interface as IF
from .ligands import aromatic_mask, mol_to_atoms

# Set by calibration against 50 measured GLP-1R agonists, 50 measured inactives
# and 85 property-matched natural-product decoys (results/calibration/calib_B).
# Only dG and rec rank: ROC AUC against the decoys is 0.836 for dG, 0.747 for
# rec, 0.853 for the two together, while shape (0.536) and hot (0.620) are at
# chance and drag the composite down to 0.792 when given weight. hot keeps its
# proper role as the hard filter below, and shape and pharm stay as reported
# columns. The 0.853/0.836 margin is inside the noise of 135 compounds, so the
# pair is kept on the mechanistic ground that rec is the only term encoding
# "binds the way the reference binds", which is the question being asked.
COMPOSITE_W = {"dG": 1.0, "rec": 1.0}
CLASH_CUT = 2.2          # A, heavy-atom
HOT_RECALL_MIN = 0.5     # pose must reproduce half the reference hotspot bits

_FF = None
FEAT_TOL = {"Donor": 2.0, "Acceptor": 2.0, "Aromatic": 2.5, "Hydrophobe": 2.5,
            "LumpedHydrophobe": 3.0, "PosIonizable": 2.5, "NegIonizable": 2.5}


def feature_factory():
    global _FF
    if _FF is None:
        _FF = ChemicalFeatures.BuildFeatureFactory(
            os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
    return _FF


def features(mol, conf_id=-1):
    out = []
    for f in feature_factory().GetFeaturesForMol(mol, confId=conf_id):
        if f.GetFamily() in FEAT_TOL:
            p = f.GetPos(conf_id)
            out.append((f.GetFamily(), np.array([p.x, p.y, p.z])))
    return out


def pharm_overlap(ref_feats, pose_feats):
    if not ref_feats:
        return float("nan")
    hit = 0
    for fam, p in ref_feats:
        tol = FEAT_TOL[fam]
        for fam2, q in pose_feats:
            if fam2 == fam and np.linalg.norm(p - q) <= tol:
                hit += 1
                break
    return hit / len(ref_feats)


def shape_sim(mol_a, mol_b):
    try:
        return 1.0 - rdShapeHelpers.ShapeTanimotoDist(mol_a, mol_b)
    except Exception:
        return float("nan")


def shape_sim_conf(mol, ref_mol, conf_id=-1, ref_conf_id=-1):
    """Shape similarity of one conformer of mol to the reference pose."""
    try:
        return 1.0 - rdShapeHelpers.ShapeTanimotoDist(mol, ref_mol, confId1=conf_id,
                                                      confId2=ref_conf_id)
    except Exception:
        return float("nan")


def clashes(rec_atoms, pose_atoms, cut=CLASH_CUT):
    d = np.linalg.norm(rec_atoms.xyz[:, None, :] - pose_atoms.xyz[None, :, :], axis=-1)
    return int((d < cut).sum())


def score_pose(mol, affinity, rec_atoms, ref_fp, hotspots, ref_mol=None,
               ref_feats=None, aff_ref=None):
    pa = mol_to_atoms(mol)
    cs = IF.interactions(rec_atoms, pa, lig_aromatic_mask=aromatic_mask(mol))
    fp = IF.fingerprint(cs)
    w, bits, hot = IF.recovery(ref_fp, fp, hotspots)
    row = {
        "dG": affinity,
        "rec": w,
        "bit_recall": bits,
        "hot": hot,
        "n_contact_res": len(cs),
        "clashes": clashes(rec_atoms, pa),
        "shape": shape_sim(mol, ref_mol) if ref_mol is not None else float("nan"),
        "pharm": pharm_overlap(ref_feats, features(mol)) if ref_feats else float("nan"),
        "contacts": [c.residue for c in cs],
    }
    if affinity is not None:
        row["ligand_efficiency"] = affinity / max(mol.GetNumHeavyAtoms(), 1)
    if aff_ref:
        row["dG_rel_ref"] = affinity - aff_ref if affinity is not None else None
    return row


def best_pose_rows(name, poses, rec_atoms, ref_fp, hotspots, ref_mol=None,
                   ref_feats=None, aff_ref=None, rank_by="composite_pose"):
    """Score every pose of one ligand, return the best by site-faithfulness."""
    rows = []
    for k, (mol, aff) in enumerate(poses):
        r = score_pose(mol, aff, rec_atoms, ref_fp, hotspots, ref_mol, ref_feats, aff_ref)
        r.update(name=name, pose=k)
        # per-ligand pose choice: faithful first, then energy
        r["composite_pose"] = (r["hot"] + r["rec"]) - 0.1 * (r["dG"] or 0)
        rows.append(r)
    if not rows:
        return None, rows
    best = max(rows, key=lambda r: r[rank_by])
    return best, rows


def add_properties(row, mol):
    row["mw"] = Descriptors.MolWt(mol)
    row["clogp"] = Descriptors.MolLogP(mol)
    row["hbd"] = Descriptors.NumHDonors(mol)
    row["hba"] = Descriptors.NumHAcceptors(mol)
    row["tpsa"] = Descriptors.TPSA(mol)
    row["rotb"] = Descriptors.NumRotatableBonds(mol)
    row["heavy"] = mol.GetNumHeavyAtoms()
    return row


def zscore(v):
    v = np.asarray(v, dtype=float)
    ok = np.isfinite(v)
    out = np.full(len(v), np.nan)
    if ok.sum() > 1 and np.nanstd(v[ok]) > 0:
        out[ok] = (v[ok] - np.nanmean(v[ok])) / np.nanstd(v[ok])
    elif ok.sum():
        out[ok] = 0.0
    return out


def composite(df, weights=None):
    """Mean weighted z-score; dG enters with a flipped sign (lower is better)."""
    import pandas as pd

    w = dict(COMPOSITE_W if weights is None else weights)
    parts, wts = [], []
    for k, wk in w.items():
        if k not in df:
            continue
        z = zscore(df[k].values)
        if k == "dG":
            z = -z
        parts.append(np.nan_to_num(z, nan=0.0) * wk)
        wts.append(np.where(np.isfinite(zscore(df[k].values)), wk, 0.0))
    if not parts:
        return pd.Series(np.zeros(len(df)), index=df.index)
    num = np.sum(parts, axis=0)
    den = np.sum(wts, axis=0)
    return pd.Series(num / np.where(den == 0, 1, den), index=df.index)


def apply_filters(df, hot_min=HOT_RECALL_MIN, max_clashes=0):
    keep = (df["hot"] >= hot_min) & (df["clashes"] <= max_clashes)
    return df[keep].copy(), df[~keep].copy()

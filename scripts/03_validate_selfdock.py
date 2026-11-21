#!/usr/bin/env python3
"""Stage 2: assay control. Redock the crystallographic ligand into its own site.

An assay that cannot recover the pose of the ligand it was built from cannot be
trusted on anything else. Pass criteria (reported, not asserted):

  top-pose heavy-atom RMSD  < 2.0 A
  hotspot recall of top pose >= 0.5

Usage: 03_validate_selfdock.py [6XOX 6X1A ...]
"""

import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

from semaglutide import dock, interface as IF, ligands as LG, score as SC
from semaglutide import targets as T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")
WORK = os.path.join(ROOT, "results", "selfdock")


def run(target, exhaustiveness=16, num_modes=9, seed=42, cpu=2, pad=5.0):
    cif = os.path.join(STRUCT, f"{target.pdb}.cif.gz")
    os.makedirs(WORK, exist_ok=True)
    rec_pdb = LG.receptor_pdb(target, cif, WORK)
    ref_mol, ref_sdf = LG.reference_ligand_mol(target, cif, WORK)
    rec, lig = IF.split_target(target, cif)

    ref_cs = IF.interactions(rec, lig, lig_aromatic_mask=LG.aromatic_mask(ref_mol))
    ref_fp = IF.fingerprint(ref_cs)
    hot = IF.hotspot_bits(ref_cs)
    ref_feats = SC.features(ref_mol)
    box = IF.ligand_box(lig, pad=pad)

    # (1) score the crystal pose in place
    _, poses, _ = dock.dock(rec_pdb, ref_sdf, box["center"], box["size"],
                            os.path.join(WORK, f"{target.pdb}_crystal_scored.sdf"),
                            score_only=True, cpu=cpu)
    aff_crystal = poses[0][1] if poses else None

    # (2) true redock: rebuild 3D from the SMILES, forget the crystal geometry
    smi = Chem.MolToSmiles(ref_mol)
    probe = LG.prepare_3d(smi, name=f"{target.pdb}_redock", seed=seed)
    probe_sdf = LG.write_sdf([probe], os.path.join(WORK, f"{target.pdb}_probe.sdf"))
    out = os.path.join(WORK, f"{target.pdb}_redock.sdf")
    _, dposes, _ = dock.dock(rec_pdb, probe_sdf, box["center"], box["size"], out,
                             exhaustiveness=exhaustiveness, num_modes=num_modes,
                             seed=seed, cpu=cpu)

    ref_h = Chem.RemoveHs(ref_mol)
    rows = []
    for k, (mol, aff) in enumerate(dposes):
        m = Chem.RemoveHs(mol)
        try:
            rmsd = rdMolAlign.CalcRMS(m, ref_h)
        except Exception:
            rmsd = float("nan")
        r = SC.score_pose(mol, aff, rec, ref_fp, hot, ref_mol, ref_feats, aff_crystal)
        r.update(pose=k, rmsd=rmsd)
        rows.append(r)

    res = {
        "pdb": target.pdb, "name": target.name, "ligand": target.ref_ligand,
        "box": box, "n_reference_contacts": len(ref_cs),
        "hotspot_bits": hot,
        "crystal_pose_affinity": aff_crystal,
        "n_poses": len(rows),
        "top_pose": {k: v for k, v in rows[0].items() if k != "contacts"} if rows else None,
        "best_rmsd": min([r["rmsd"] for r in rows], default=float("nan")),
        "poses": [{k: v for k, v in r.items() if k != "contacts"} for r in rows],
        "pass_rmsd_2A": bool(rows and rows[0]["rmsd"] < 2.0),
        "pass_hotspot": bool(rows and rows[0]["hot"] >= SC.HOT_RECALL_MIN),
    }
    with open(os.path.join(WORK, f"{target.pdb}_selfdock.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    t = res["top_pose"]
    print(f"{target.pdb}  {target.ref_ligand}: crystal score {aff_crystal} kcal/mol | "
          f"top pose dG {t['dG']:.2f}, RMSD {t['rmsd']:.2f} A (best of {len(rows)}: "
          f"{res['best_rmsd']:.2f}) | rec {t['rec']:.2f} hot {t['hot']:.2f} "
          f"shape {t['shape']:.2f} pharm {t['pharm']:.2f} clashes {t['clashes']}")
    return res


def main(argv):
    pdbs = argv or ["6XOX", "6X1A"]
    for p in pdbs:
        run(T.BY_PDB[p.upper()])


if __name__ == "__main__":
    main(sys.argv[1:])

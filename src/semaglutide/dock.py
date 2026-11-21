"""Docking driver (smina, with a vina fallback).

smina is used because it reads plain PDB receptors and SDF ligands, scores and
minimises poses in place, and takes an explicit box -- which is what the assay
needs, since the box always comes from a crystallographic reference ligand.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile

from rdkit import Chem


#: extra places to look for the engine (conda envs are not on PATH here)
EXTRA_BINDIRS = [
    os.environ.get("SMINA_BIN", ""),
    os.path.expanduser("~/anaconda3/envs/smina/bin"),
    os.path.expanduser("~/anaconda3/envs/semaglutide/bin"),
    os.path.expanduser("~/micromamba/envs/semaglutide/bin"),
]


def engine(name=None):
    for e in ([name] if name else ["smina", "vina", "gnina"]):
        if not e:
            continue
        p = shutil.which(e)
        if p:
            return e, p
        for d in EXTRA_BINDIRS:
            if d and os.path.isfile(os.path.join(d, e)):
                return e, os.path.join(d, e)
    raise RuntimeError("no docking engine found; see README (conda create -n smina "
                       "-c conda-forge smina) or set SMINA_BIN")


def dock(receptor_pdb, ligand_sdf, center, size, out_sdf, exhaustiveness=16,
         num_modes=9, seed=42, cpu=2, minimize_only=False, score_only=False,
         engine_name="smina", extra=()):
    """Run the engine; return the output SDF path and per-pose affinities."""
    name, exe = engine(engine_name)
    cmd = [exe, "-r", receptor_pdb, "-l", ligand_sdf, "-o", out_sdf,
           "--center_x", str(center[0]), "--center_y", str(center[1]),
           "--center_z", str(center[2]),
           "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2]),
           "--seed", str(seed), "--cpu", str(cpu)]
    if score_only:
        cmd += ["--score_only"]
    elif minimize_only:
        cmd += ["--minimize"]
    else:
        cmd += ["--exhaustiveness", str(exhaustiveness), "--num_modes", str(num_modes)]
    cmd += list(extra)
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"{name} failed:\n{res.stdout[-2000:]}\n{res.stderr[-2000:]}")
    return out_sdf, read_poses(out_sdf), res.stdout


def read_poses(sdf):
    """Poses with their engine score (smina writes 'minimizedAffinity')."""
    out = []
    if not os.path.exists(sdf):
        return out
    for m in Chem.SDMolSupplier(sdf, removeHs=False, sanitize=True):
        if m is None:
            continue
        aff = None
        for tag in ("minimizedAffinity", "CNNaffinity", "affinity", "Affinity"):
            if m.HasProp(tag):
                aff = float(m.GetProp(tag))
                break
        out.append((m, aff))
    return out


def dock_many(receptor_pdb, mols, center, size, outdir, prefix="dock", **kw):
    """Dock a list of prepared 3D mols one at a time; return [(name, poses)]."""
    os.makedirs(outdir, exist_ok=True)
    results = []
    for i, mol in enumerate(mols):
        if mol is None:
            continue
        nm = mol.GetProp("_Name") if mol.HasProp("_Name") else f"lig{i}"
        safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in nm)[:60]
        with tempfile.NamedTemporaryFile("w", suffix=".sdf", delete=False) as fh:
            tmp = fh.name
        w = Chem.SDWriter(tmp)
        w.write(mol)
        w.close()
        out = os.path.join(outdir, f"{prefix}_{i:05d}_{safe}.sdf")
        try:
            _, poses, _ = dock(receptor_pdb, tmp, center, size, out, **kw)
            results.append((nm, out, poses))
        except Exception as exc:  # a failed ligand must not stop the run
            results.append((nm, out, []))
            print(f"  ! {nm}: {exc}".split("\n")[0])
        finally:
            os.unlink(tmp)
    return results

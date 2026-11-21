"""Reference-ligand extraction and 3D ligand preparation (RDKit)."""

from __future__ import annotations

import os
import urllib.request

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from .struct import Atoms, read_cif, write_pdb


def fetch_ideal_sdf(comp_id, outdir):
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f"{comp_id}_ideal.sdf")
    if not os.path.exists(path):
        urllib.request.urlretrieve(
            f"https://files.rcsb.org/ligands/download/{comp_id}_ideal.sdf", path)
    return path


def reference_ligand_mol(target, cif_path, workdir, comp_id=None):
    """RDKit mol of the crystallographic ligand pose, bond orders from the CCD."""
    comp_id = comp_id or target.ref_ligand
    if comp_id.startswith("chain:"):
        raise ValueError("peptide ligand: use interface.subsite_boxes instead")
    at = read_cif(cif_path)
    at = at.select((at.comp == comp_id) & (at.element != "H"))
    if len(at) == 0:
        raise ValueError(f"{comp_id} not found in {cif_path}")
    # one copy only (first chain / seq)
    at = at.select((at.chain == at.chain[0]) & (at.seq == at.seq[0]))
    os.makedirs(workdir, exist_ok=True)
    pdb = write_pdb(at, os.path.join(workdir, f"{target.pdb}_{comp_id}.pdb"))
    raw = Chem.MolFromPDBFile(pdb, removeHs=True, sanitize=False)
    tpl = Chem.MolFromMolFile(fetch_ideal_sdf(comp_id, workdir), removeHs=True)
    mol = AllChem.AssignBondOrdersFromTemplate(tpl, raw)
    mol.SetProp("_Name", f"{comp_id}@{target.pdb}")
    out = os.path.join(workdir, f"{target.pdb}_{comp_id}.sdf")
    Chem.MolToMolFile(mol, out)
    return mol, out


def receptor_pdb(target, cif_path, outdir, keep_lipids=False):
    """Receptor-only PDB for docking (ligand, G protein, waters removed)."""
    from .struct import LIPIDS, SOLVENT

    at = read_cif(cif_path)
    at = at.select(at.chain == target.receptor_chain)
    drop = set(SOLVENT) | (set() if keep_lipids else set(LIPIDS))
    at = at.select(~np.isin(at.comp, list(drop)))
    at = at.select(at.group == "ATOM")
    os.makedirs(outdir, exist_ok=True)
    return write_pdb(at, os.path.join(outdir, f"{target.pdb}_receptor.pdb"))


def prepare_3d(smiles, name="lig", n_conf=1, seed=0xf00d, max_iters=500):
    """SMILES -> 3D mol with hydrogens, MMFF minimised."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conf, params=ps)
    if not len(cids):
        return None
    try:
        AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=max_iters)
    except Exception:
        AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=max_iters)
    mol.SetProp("_Name", name)
    return mol


def write_sdf(mols, path):
    w = Chem.SDWriter(path)
    for m in mols:
        if m is None:
            continue
        w.write(m)
    w.close()
    return path


def mol_to_atoms(mol, conf_id=-1, comp="LIG") -> Atoms:
    """RDKit conformer -> Atoms, so interface.interactions() can score a pose."""
    m = Chem.RemoveHs(mol)
    c = m.GetConformer(conf_id)
    n = m.GetNumAtoms()
    pos = np.array([list(c.GetAtomPosition(i)) for i in range(n)])
    el = np.array([a.GetSymbol().upper() for a in m.GetAtoms()])
    names = np.array([f"{a.GetSymbol()}{i+1}" for i, a in enumerate(m.GetAtoms())])
    return Atoms(group=np.full(n, "HETATM"), atom=names,
                 altloc=np.full(n, "."), comp=np.full(n, comp),
                 chain=np.full(n, "L"), seq=np.full(n, 1),
                 x=pos[:, 0], y=pos[:, 1], z=pos[:, 2], element=el,
                 occ=np.ones(n), model=np.ones(n, dtype=int))


def aromatic_mask(mol):
    m = Chem.RemoveHs(mol)
    return np.array([a.GetIsAromatic() for a in m.GetAtoms()])

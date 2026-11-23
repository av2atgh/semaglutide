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


def peptide_fragment_mol(target, cif_path, lo, hi, workdir, chain=None):
    """RDKit mol of a peptide-ligand segment, in the receptor frame.

    Used as the reference pose for the semaglutide subsites, which have no
    small-molecule reference. Bonds come from proximity, since the segment is
    a fragment and carries non-standard residues (Aib8 in semaglutide); the
    mol is sanitised best effort and is used only for shape and pharmacophore
    comparison, never for energetics.
    """
    from .interface import split_target

    _, lig = split_target(target, cif_path)
    m = (lig.group == "ATOM") & (lig.seq >= lo) & (lig.seq <= hi)
    if chain:
        m &= lig.chain == chain
    sub = lig.select(m)
    if len(sub) == 0:
        raise ValueError(f"no peptide atoms in {target.pdb} residues {lo}-{hi}")
    os.makedirs(workdir, exist_ok=True)
    pdb = write_pdb(sub, os.path.join(workdir, f"{target.pdb}_pep{lo}-{hi}.pdb"))
    mol = Chem.MolFromPDBFile(pdb, removeHs=True, sanitize=False,
                              proximityBonding=True)
    if mol is None:
        raise ValueError(f"could not read peptide fragment from {pdb}")
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^
                         Chem.SanitizeFlags.SANITIZE_PROPERTIES ^
                         Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    mol.SetProp("_Name", f"{target.pdb}_peptide_{lo}-{hi}")
    return mol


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

    # Embedding can abort rather than fail: RDKit 2026.03.6 raises
    # "Invariant Violation: bad direction in linearSearch" out of the BFGS
    # optimiser on some molecules, which killed an unattended shard 16 hours
    # in, 9250 compounds of 10000. No single molecule may do that, so a failed
    # embedding is retried once without the small-ring torsion terms the
    # failure comes from, and then given up on.
    cids = []
    for attempt, small_rings in enumerate((True, False)):
        ps = AllChem.ETKDGv3()
        ps.randomSeed = seed + attempt
        ps.useSmallRingTorsions = small_rings
        try:
            cids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conf, params=ps)
        except Exception:
            cids = []
        if len(cids):
            break
    if not len(cids):
        return None
    try:
        AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=max_iters)
    except Exception:
        try:
            AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=max_iters)
        except Exception:
            pass  # an unminimised embedding still aligns and docks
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

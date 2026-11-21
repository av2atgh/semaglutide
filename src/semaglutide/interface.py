"""Interface analysis: contacts, interaction fingerprints, subsites, buried area.

Everything here is geometric and element based, so it runs on any of the
reference complexes (peptide or small molecule ligand) with the same code.
The reference fingerprints produced here are the yardstick the screen is
scored against: a candidate is only interesting if its docked pose reproduces
the reference contacts, not merely if it docks with a good number.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, asdict

import numpy as np

from .struct import Atoms, SOLVENT, read_cif

# van der Waals radii (A), enough for SASA bookkeeping
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47,
       "CL": 1.75, "BR": 1.85, "I": 1.98, "H": 1.20}
DEFAULT_R = 1.70

ANION = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
CATION = {("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"), ("LYS", "NZ"),
          ("HIS", "ND1"), ("HIS", "NE2")}
AROMATIC_RES = {"PHE", "TYR", "TRP", "HIS"}
AROM_ATOMS = {
    "PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"],
    "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"],
    "HIS": ["CG", "ND1", "CD2", "CE1", "NE2"],
}

# GLP-1R domain boundaries (UniProt P43220 numbering, as used in the PDB files)
ECD_MAX = 127      # extracellular domain ends ~ residue 127
TM1_START = 136


def split_target(target, cif_path, drop_solvent=True):
    """Return (receptor, ligand) Atoms for a Target."""
    at = read_cif(cif_path)
    at = at.select(at.element != "H")
    if drop_solvent:
        at = at.select(~np.isin(at.comp, list(SOLVENT)))
    rec = at.select((at.chain == target.receptor_chain) & (at.group == "ATOM"))
    spec = target.ref_ligand
    masks = []
    for part in spec.split("+"):
        part = part.strip()
        if part.startswith("chain:"):
            masks.append(at.chain == part.split(":", 1)[1])
        else:
            masks.append(at.comp == part)
    m = masks[0]
    for extra in masks[1:]:
        m = m | extra
    lig = at.select(m & (at.chain != target.receptor_chain) | (m & (at.group == "HETATM")))
    if len(lig) == 0:
        raise ValueError(f"no ligand atoms for {target.pdb} ({spec})")
    return rec, lig


# --- contacts and fingerprints ---------------------------------------------

@dataclass
class Contact:
    residue: str          # e.g. "R:Arg190"
    resnum: int
    resname: str
    n_atom_pairs: int
    min_dist: float
    types: tuple          # subset of hydrophobic / polar / ionic / aromatic
    ligand_parts: tuple    # ligand residue numbers (peptide) or atom names

    def bits(self):
        return {f"{self.residue}|{t}" for t in self.types}


def _pairs(rec: Atoms, lig: Atoms, cutoff):
    d = np.linalg.norm(rec.xyz[:, None, :] - lig.xyz[None, :, :], axis=-1)
    ri, li = np.where(d <= cutoff)
    return ri, li, d


def interactions(rec: Atoms, lig: Atoms, cutoff=4.5, polar_cut=3.5, ionic_cut=4.5,
                 arom_cut=5.5, lig_aromatic_mask=None):
    """Per-receptor-residue typed interactions with the ligand."""
    ri, li, d = _pairs(rec, lig, cutoff)
    by_res = {}
    for a, b in zip(ri, li):
        key = (rec.chain[a], int(rec.seq[a]), rec.comp[a])
        by_res.setdefault(key, []).append((a, b, d[a, b]))
    out = []
    for (ch, num, name), plist in sorted(by_res.items(), key=lambda kv: kv[0][1]):
        types, parts = set(), set()
        for a, b, dist in plist:
            re_, le = rec.element[a], lig.element[b]
            ra, la = rec.atom[a], lig.atom[b]
            if re_ in ("C", "S") and le in ("C", "S", "F", "CL", "BR", "I"):
                types.add("hydrophobic")
            if re_ in ("N", "O") and le in ("N", "O") and dist <= polar_cut:
                types.add("polar")
            if dist <= ionic_cut:
                if (name, ra) in ANION and le == "N":
                    types.add("ionic")
                if (name, ra) in CATION and le == "O":
                    types.add("ionic")
            parts.add(str(lig.seq[b]) if lig.group[b] == "ATOM" else la)
        if name in AROMATIC_RES:
            ring = rec.select((rec.chain == ch) & (rec.seq == num) &
                              np.isin(rec.atom, AROM_ATOMS[name]))
            if len(ring) >= 5:
                c = ring.xyz.mean(axis=0)
                dd = np.linalg.norm(lig.xyz - c, axis=1)
                if lig_aromatic_mask is not None:
                    dd = dd[lig_aromatic_mask] if lig_aromatic_mask.any() else dd
                if dd.min() <= arom_cut:
                    types.add("aromatic")
        if types:
            out.append(Contact(f"{ch}:{name.title()}{num}", num, name,
                               len(plist), float(min(p[2] for p in plist)),
                               tuple(sorted(types)), tuple(sorted(parts))))
    return out


def fingerprint(contacts):
    """Weighted interaction fingerprint: bit -> number of atom pairs."""
    fp = {}
    for c in contacts:
        for b in c.bits():
            fp[b] = fp.get(b, 0) + c.n_atom_pairs
    return fp


def recovery(ref_fp, fp, hotspots=None):
    """Fraction of reference interaction weight reproduced by a pose.

    Returns (weighted recovery, plain bit recall, hotspot recall).
    """
    tot = sum(ref_fp.values()) or 1
    w = sum(min(v, fp.get(b, 0)) for b, v in ref_fp.items()) / tot
    bits = len(set(ref_fp) & set(fp)) / max(len(ref_fp), 1)
    hs = 1.0
    if hotspots:
        hs = len([h for h in hotspots if h in fp]) / max(len(hotspots), 1)
    return w, bits, hs


def hotspot_bits(contacts, n=8, min_pairs=6):
    """The reference bits a pose must reproduce to count as site-faithful."""
    ranked = sorted(contacts, key=lambda c: -c.n_atom_pairs)
    bits = []
    for c in ranked:
        if c.n_atom_pairs < min_pairs:
            continue
        for b in sorted(c.bits()):
            bits.append(b)
        if len({b.split("|")[0] for b in bits}) >= n:
            break
    return bits


# --- buried surface --------------------------------------------------------

def _sphere(n=200):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.cos(theta) * np.sin(phi),
                            np.sin(theta) * np.sin(phi), np.cos(phi)])


def sasa(atoms: Atoms, probe=1.4, n_points=200):
    """Shrake-Rupley SASA per atom (A^2)."""
    r = np.array([VDW.get(e, DEFAULT_R) for e in atoms.element]) + probe
    xyz = atoms.xyz
    sp = _sphere(n_points)
    out = np.zeros(len(atoms))
    d = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=-1)
    for i in range(len(atoms)):
        nb = np.where((d[i] < r[i] + r.max()) & (np.arange(len(atoms)) != i))[0]
        nb = nb[d[i, nb] < r[i] + r[nb]]
        pts = xyz[i] + r[i] * sp
        if len(nb):
            dd = np.linalg.norm(pts[:, None, :] - xyz[nb][None, :, :], axis=-1)
            free = (dd >= r[nb][None, :]).all(axis=1)
        else:
            free = np.ones(len(pts), dtype=bool)
        out[i] = 4 * np.pi * r[i] ** 2 * free.mean()
    return out


def buried_area(rec: Atoms, lig: Atoms, n_points=200):
    """Total buried surface area of the complex, A^2 (both sides, /2 = interface)."""
    both = Atoms(**{k: np.concatenate([getattr(rec, k), getattr(lig, k)])
                    for k in rec.__dataclass_fields__})
    s_rec, s_lig, s_both = sasa(rec, n_points=n_points), sasa(lig, n_points=n_points), sasa(both, n_points=n_points)
    return float((s_rec.sum() + s_lig.sum() - s_both.sum()) / 2)


# --- subsites --------------------------------------------------------------

PEPTIDE_SUBSITES = {
    "A1": (7, 12),    # N-terminal segment, deep in the TM bundle: activation
    "A2": (13, 20),   # mid segment, upper TMD / ECL walls
    "A3": (21, 40),   # C-terminal helix in the ECD groove: affinity
}


def subsite_boxes(rec: Atoms, lig: Atoms, pad=4.0, subsites=None):
    """Docking boxes, one per ligand subsite, plus its receptor residue shell."""
    subsites = subsites or PEPTIDE_SUBSITES
    boxes = {}
    peptide = lig.group == "ATOM"
    for name, (lo, hi) in subsites.items():
        m = peptide & (lig.seq >= lo) & (lig.seq <= hi)
        if m.sum() == 0:
            continue
        sub = lig.select(m)
        cs = interactions(rec, sub)
        c = sub.xyz.mean(axis=0)
        size = sub.xyz.max(axis=0) - sub.xyz.min(axis=0) + 2 * pad
        boxes[name] = {
            "ligand_residues": [int(s) for s in sorted(set(sub.seq))],
            "center": [round(float(v), 2) for v in c],
            "size": [round(float(v), 2) for v in size],
            "n_contact_residues": len(cs),
            "contact_residues": [c_.residue for c_ in cs],
            "buried_area": round(buried_area(rec, sub), 1),
        }
    return boxes


def ligand_box(lig: Atoms, pad=5.0):
    c = lig.xyz.mean(axis=0)
    size = lig.xyz.max(axis=0) - lig.xyz.min(axis=0) + 2 * pad
    return {"center": [round(float(v), 2) for v in c],
            "size": [round(float(v), 2) for v in size]}


def report(target, cif_path, n_points=200):
    rec, lig = split_target(target, cif_path)
    cs = interactions(rec, lig)
    fp = fingerprint(cs)
    rep = {
        "pdb": target.pdb, "name": target.name, "site": target.site,
        "n_receptor_atoms": len(rec), "n_ligand_atoms": len(lig),
        "ligand_is_peptide": bool((lig.group == "ATOM").sum() > 0),
        "buried_area_A2": round(buried_area(rec, lig, n_points=n_points), 1),
        "n_contact_residues": len(cs),
        "contacts": [asdict(c) for c in cs],
        "fingerprint": fp,
        "hotspot_bits": hotspot_bits(cs),
        "box": ligand_box(lig),
        "ecd_contacts": [c.residue for c in cs if c.resnum <= ECD_MAX],
        "tmd_contacts": [c.residue for c in cs if c.resnum >= TM1_START],
    }
    if rep["ligand_is_peptide"]:
        rep["subsites"] = subsite_boxes(rec, lig)
    return rep


def save(obj, path):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, default=float)
    return path

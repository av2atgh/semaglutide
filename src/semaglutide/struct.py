"""Minimal, dependency-free mmCIF atom_site reader plus PDB/PDBQT writers.

Only the atom_site loop is parsed, which is all the assay needs. Author
numbering and author chain ids are used throughout (they are the ones quoted
in the structural papers).
"""

from __future__ import annotations

import gzip
import io
import os
from dataclasses import dataclass

import numpy as np

_FIELDS = {
    "group_PDB": "group",
    "label_atom_id": "atom",
    "label_alt_id": "altloc",
    "auth_comp_id": "comp",
    "label_comp_id": "comp_label",
    "auth_asym_id": "chain",
    "label_asym_id": "chain_label",
    "auth_seq_id": "seq",
    "label_seq_id": "seq_label",
    "Cartn_x": "x",
    "Cartn_y": "y",
    "Cartn_z": "z",
    "type_symbol": "element",
    "occupancy": "occ",
    "pdbx_PDB_model_num": "model",
}


@dataclass
class Atoms:
    group: np.ndarray
    atom: np.ndarray
    altloc: np.ndarray
    comp: np.ndarray
    chain: np.ndarray
    seq: np.ndarray
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    element: np.ndarray
    occ: np.ndarray
    model: np.ndarray

    def __len__(self):
        return len(self.atom)

    @property
    def xyz(self) -> np.ndarray:
        return np.column_stack([self.x, self.y, self.z])

    def select(self, mask) -> "Atoms":
        mask = np.asarray(mask)
        return Atoms(**{k: getattr(self, k)[mask] for k in self.__dataclass_fields__})

    def residue_keys(self) -> np.ndarray:
        return np.array([f"{c}:{s}:{r}" for c, s, r in zip(self.chain, self.seq, self.comp)])

    def heavy(self) -> "Atoms":
        return self.select(self.element != "H")


def _open(path):
    if str(path).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"))
    return open(path, "r")


def _tokens(line):
    out, i, n = [], 0, len(line)
    while i < n:
        c = line[i]
        if c in " \t":
            i += 1
            continue
        if c in "'\"":
            j = i + 1
            while j < n and line[j] != c:
                j += 1
            out.append(line[i + 1 : j])
            i = j + 1
        else:
            j = i
            while j < n and line[j] not in " \t":
                j += 1
            out.append(line[i:j])
            i = j
    return out


def read_cif(path, model=1) -> Atoms:
    """Parse the _atom_site loop of an mmCIF file."""
    cols, rows, in_loop, reading = [], [], False, False
    with _open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                in_loop = True
                cols.append(s.split(".", 1)[1].split()[0])
                continue
            if in_loop and not reading:
                if s.startswith("#") or not s:
                    continue
                reading = True
            if reading:
                if s.startswith(("#", "loop_", "_", "data_")) or not s:
                    break
                rows.append(_tokens(s))
    if not rows:
        raise ValueError(f"no atom_site records in {path}")
    idx = {c: i for i, c in enumerate(cols)}
    ncol = len(cols)
    rows = [r for r in rows if len(r) == ncol]
    arr = np.array(rows, dtype=object)

    def col(name, default=""):
        for cif_name, short in _FIELDS.items():
            if short == name and cif_name in idx:
                return arr[:, idx[cif_name]]
        # fall back to the label_* variant
        alt = {"comp": "comp_label", "chain": "chain_label", "seq": "seq_label"}.get(name)
        if alt:
            for cif_name, short in _FIELDS.items():
                if short == alt and cif_name in idx:
                    return arr[:, idx[cif_name]]
        return np.full(len(arr), default, dtype=object)

    def num(a, dtype=float, default=0.0):
        out = np.empty(len(a), dtype=dtype)
        for i, v in enumerate(a):
            try:
                out[i] = dtype(v)
            except Exception:
                out[i] = default
        return out

    at = Atoms(
        group=col("group").astype(str),
        atom=col("atom").astype(str),
        altloc=col("altloc").astype(str),
        comp=col("comp").astype(str),
        chain=col("chain").astype(str),
        seq=num(col("seq"), int, -9999),
        x=num(col("x")),
        y=num(col("y")),
        z=num(col("z")),
        element=np.array([str(e).strip().upper() for e in col("element")]),
        occ=num(col("occ", "1.0")),
        model=num(col("model", "1"), int, 1),
    )
    if model is not None:
        at = at.select(at.model == model)
    # drop alternate locations other than the first
    at = at.select(np.isin(at.altloc, [".", "", "A", "?"]))
    return at


def write_pdb(atoms: Atoms, path):
    """Write a PDB file (coordinates + element only; enough for docking prep)."""
    chain_map = {}
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
    with open(path, "w") as fh:
        for i in range(len(atoms)):
            ch = atoms.chain[i]
            if len(ch) != 1:
                chain_map.setdefault(ch, letters[len(chain_map) % len(letters)])
                ch = chain_map[ch]
            name = atoms.atom[i]
            an = f" {name:<3s}" if len(name) < 4 else name[:4]
            fh.write(
                "{:<6s}{:>5d} {:4s}{:1s}{:>3s} {:1s}{:>4d}{:1s}   "
                "{:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}          {:>2s}\n".format(
                    "HETATM" if atoms.group[i] == "HETATM" else "ATOM",
                    (i % 99999) + 1, an, " ", atoms.comp[i][:3], ch,
                    atoms.seq[i] % 10000, " ",
                    atoms.x[i], atoms.y[i], atoms.z[i], 1.0, 0.0,
                    atoms.element[i][:2],
                )
            )
        fh.write("END\n")
    return path


SOLVENT = {
    "HOH", "DOD", "WAT", "SO4", "PO4", "CL", "NA", "K", "MG", "CA", "ZN", "GOL",
    "EDO", "PEG", "32M", "P6G", "1PE", "ACT", "DMS", "TRS", "IOD", "BR", "NAG", "BMA", "MAN", "FUC",
}
LIPIDS = {"CLR", "CHS", "OLA", "OLB", "OLC", "PLM", "MYR", "STE", "PC1", "LMT", "LMN", "Y01"}


def ligand_candidates(atoms: Atoms, min_atoms=10):
    """Non-polymer residues that look like a drug-sized ligand."""
    het = atoms.select(atoms.group == "HETATM")
    out = {}
    for comp in sorted(set(het.comp)):
        if comp in SOLVENT or comp in LIPIDS:
            continue
        sel = het.select(het.comp == comp)
        n = len(sel.select(sel.element != "H"))
        if n >= min_atoms:
            out[comp] = n
    return out


def chain_inventory(atoms: Atoms):
    inv = {}
    for ch in sorted(set(atoms.chain)):
        sel = atoms.select(atoms.chain == ch)
        res = sorted(set(zip(sel.seq, sel.comp)))
        inv[ch] = {
            "n_atoms": int(len(sel)),
            "n_residues": len(res),
            "polymer": bool((sel.group == "ATOM").sum() > 0),
            "comps": sorted({c for _, c in res})[:8],
            "seq_range": [int(sel.seq.min()), int(sel.seq.max())],
        }
    return inv


def fetch_cif(pdb_id, outdir, overwrite=False):
    import urllib.request

    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f"{pdb_id.upper()}.cif.gz")
    if os.path.exists(path) and not overwrite:
        return path
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif.gz"
    urllib.request.urlretrieve(url, path)
    return path

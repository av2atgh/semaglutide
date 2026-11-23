"""Kabsch superposition, used to transfer a box between class B1 receptors.

The peptide N-terminal segment sits in the same place in every class B1
receptor-agonist complex, so its CA atoms give a frame-to-frame transform
without needing a sequence alignment of the receptors.
"""

from __future__ import annotations

import numpy as np

from .struct import Atoms


def kabsch(p, q):
    """Rotation R and translation t with R @ p.T + t ~= q.T (p, q: (n,3))."""
    pc, qc = p.mean(0), q.mean(0)
    h = (p - pc).T @ (q - qc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    r = vt.T @ np.diag([1, 1, d]) @ u.T
    return r, qc - r @ pc


def rmsd(p, q):
    return float(np.sqrt(((p - q) ** 2).sum(1).mean()))


def peptide_ca(lig: Atoms, lo, hi):
    m = (lig.atom == "CA") & (lig.seq >= lo) & (lig.seq <= hi)
    sub = lig.select(m)
    order = np.argsort(sub.seq)
    return sub.xyz[order], sub.seq[order]


def transform_between(lig_a: Atoms, span_a, lig_b: Atoms, span_b):
    """Transform taking coordinates in frame A to frame B, plus the fit RMSD."""
    pa, _ = peptide_ca(lig_a, *span_a)
    pb, _ = peptide_ca(lig_b, *span_b)
    n = min(len(pa), len(pb))
    if n < 4:
        raise ValueError(f"only {n} CA pairs available for superposition")
    r, t = kabsch(pa[:n], pb[:n])
    fit = rmsd((r @ pa[:n].T).T + t, pb[:n])
    return (lambda x: (r @ np.atleast_2d(x).T).T + t), fit


# --- receptor-to-receptor superposition ------------------------------------
#
# The peptide-anchored transform above is only valid when the box being carried
# was defined in the frame of a peptide-bound structure. The orforglipron box
# comes from 6XOX, which has no peptide, so carrying it with a 7KI0 peptide fit
# maps it into solvent. A box is instead carried between receptors by
# superposing the receptor chains themselves, matched by sequence.

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
       "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
       "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
       "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
       "MSE": "M", "HID": "H", "HIE": "H", "HIP": "H", "CSO": "C"}

_B62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_B62_ROWS = """
 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""
_B62 = {}
for _i, _row in enumerate(_B62_ROWS.strip().splitlines()):
    for _j, _v in enumerate(_row.split()):
        _B62[(_B62_ORDER[_i], _B62_ORDER[_j])] = int(_v)


def _sub(a, b):
    return _B62.get((a, b), -1)


def ca_sequence(rec: Atoms):
    """CA coordinates and the one-letter sequence, in residue order."""
    m = (rec.atom == "CA") & np.isin(rec.comp, list(AA3))
    sub = rec.select(m)
    order = np.argsort(sub.seq)
    xyz, comp, seq = sub.xyz[order], sub.comp[order], sub.seq[order]
    keep = np.ones(len(seq), bool)
    keep[1:] = seq[1:] != seq[:-1]          # one CA per residue, drop altlocs
    xyz, comp = xyz[keep], comp[keep]
    return xyz, "".join(AA3[c] for c in comp)


def nw_pairs(sa, sb, gap_open=-11, gap_extend=-1):
    """Gotoh global alignment; returns the list of aligned (i, j) index pairs."""
    n, m = len(sa), len(sb)
    neg = -1e9
    # M: match state, X: gap in b, Y: gap in a
    mm = np.full((n + 1, m + 1), neg)
    gx = np.full((n + 1, m + 1), neg)
    gy = np.full((n + 1, m + 1), neg)
    pm = np.zeros((n + 1, m + 1), np.int8)
    px = np.zeros((n + 1, m + 1), np.int8)
    py = np.zeros((n + 1, m + 1), np.int8)
    mm[0, 0] = 0.0
    for i in range(1, n + 1):
        gx[i, 0] = gap_open + (i - 1) * gap_extend
        px[i, 0] = 1 if i > 1 else 0
    for j in range(1, m + 1):
        gy[0, j] = gap_open + (j - 1) * gap_extend
        py[0, j] = 2 if j > 1 else 0
    for i in range(1, n + 1):
        ai = sa[i - 1]
        for j in range(1, m + 1):
            s = _sub(ai, sb[j - 1])
            cand = (mm[i - 1, j - 1], gx[i - 1, j - 1], gy[i - 1, j - 1])
            k = int(np.argmax(cand))
            mm[i, j] = cand[k] + s
            pm[i, j] = k
            cand = (mm[i - 1, j] + gap_open, gx[i - 1, j] + gap_extend)
            k = int(np.argmax(cand))
            gx[i, j] = cand[k]
            px[i, j] = k            # 0 from M, 1 from X
            cand = (mm[i, j - 1] + gap_open, gy[i, j - 1] + gap_extend)
            k = int(np.argmax(cand))
            gy[i, j] = cand[k]
            py[i, j] = k            # 0 from M, 1 from Y
    i, j = n, m
    state = int(np.argmax((mm[n, m], gx[n, m], gy[n, m])))
    pairs = []
    while i > 0 or j > 0:
        if state == 0:
            pairs.append((i - 1, j - 1))
            state = int(pm[i, j])
            if state == 1:
                state = 1
            elif state == 2:
                state = 2
            i, j = i - 1, j - 1
        elif state == 1:
            state = 0 if px[i, j] == 0 else 1
            i -= 1
        else:
            state = 0 if py[i, j] == 0 else 2
            j -= 1
        if i == 0 and j == 0:
            break
    return pairs[::-1]


def superpose_receptors(rec_a: Atoms, rec_b: Atoms, cycles=6, cut=4.0):
    """Transform from frame A to frame B from the two receptor chains.

    Residues are matched by a BLOSUM62 global alignment of the CA sequences,
    then fitted with Kabsch and refined by dropping pairs that stay far apart,
    which removes the loops and leaves the TM bundle driving the fit.

    Returns (fn, rmsd, n_pairs, identity).
    """
    xa, sa = ca_sequence(rec_a)
    xb, sb = ca_sequence(rec_b)
    pairs = nw_pairs(sa, sb)
    if len(pairs) < 30:
        raise ValueError(f"only {len(pairs)} aligned residues")
    ia = np.array([p[0] for p in pairs])
    ib = np.array([p[1] for p in pairs])
    ident = float(np.mean([sa[i] == sb[j] for i, j in pairs]))
    use = np.ones(len(ia), bool)
    r, t = kabsch(xa[ia], xb[ib])
    for _ in range(cycles):
        r, t = kabsch(xa[ia[use]], xb[ib[use]])
        d = np.linalg.norm((r @ xa[ia].T).T + t - xb[ib], axis=1)
        new = d <= max(cut, np.median(d[use]) * 2)
        if new.sum() < 30 or (new == use).all():
            break
        use = new
    fit = rmsd((r @ xa[ia[use]].T).T + t, xb[ib[use]])
    return (lambda x: (r @ np.atleast_2d(x).T).T + t), fit, int(use.sum()), ident


def nearest_atom(point, atoms: Atoms):
    """Distance from a point to the closest atom, for sanity-checking a box."""
    return float(np.linalg.norm(atoms.xyz - np.atleast_2d(point), axis=1).min())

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

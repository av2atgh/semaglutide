#!/usr/bin/env python3
"""Stage 1: turn each reference complex into a reference interaction fingerprint.

Outputs results/reference/<PDB>.json and a short human-readable summary
results/reference/summary.md.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from semaglutide import interface as IF
from semaglutide import targets as T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")
OUT = os.path.join(ROOT, "results", "reference")


def main(which=None):
    os.makedirs(OUT, exist_ok=True)
    tl = T.ALL if which is None else [T.BY_PDB[w.upper()] for w in which]
    lines = ["# Reference interfaces", ""]
    for t in tl:
        cif = os.path.join(STRUCT, f"{t.pdb}.cif.gz")
        rep = IF.report(t, cif)
        IF.save(rep, os.path.join(OUT, f"{t.pdb}.json"))
        lines += [
            f"## {t.pdb} — {t.name}  (site {t.site})",
            "",
            f"- ligand atoms {rep['n_ligand_atoms']}, "
            f"buried area {rep['buried_area_A2']:.0f} A^2, "
            f"{rep['n_contact_residues']} contact residues "
            f"({len(rep['ecd_contacts'])} ECD / {len(rep['tmd_contacts'])} TMD)",
            f"- hotspot bits: {', '.join(rep['hotspot_bits'])}",
            f"- box center {rep['box']['center']}, size {rep['box']['size']}",
        ]
        if "subsites" in rep:
            for name, s in rep["subsites"].items():
                lines.append(
                    f"- subsite {name} (ligand res {s['ligand_residues'][0]}-"
                    f"{s['ligand_residues'][-1]}): {s['n_contact_residues']} residues, "
                    f"buried {s['buried_area']:.0f} A^2, center {s['center']}, size {s['size']}"
                )
        lines.append("")
        print("\n".join(lines[-8:]))
    with open(os.path.join(OUT, "summary.md"), "w") as fh:
        fh.write("\n".join(lines))
    print("wrote", os.path.join(OUT, "summary.md"))


if __name__ == "__main__":
    main(sys.argv[1:] or None)

#!/usr/bin/env python3
"""Download the reference structures and report chains / candidate ligands."""

import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from semaglutide import targets as T
from semaglutide.struct import chain_inventory, fetch_cif, ligand_candidates, read_cif

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT, "data", "structures")


def main():
    inv = {}
    for t in T.ALL:
        path = fetch_cif(t.pdb, OUT)
        at = read_cif(path)
        inv[t.pdb] = {
            "name": t.name,
            "site": t.site,
            "declared_receptor_chain": t.receptor_chain,
            "declared_ref_ligand": t.ref_ligand,
            "chains": chain_inventory(at),
            "ligand_candidates": ligand_candidates(at),
            "all_het_comps": sorted(set(at.select(at.group == "HETATM").comp)),
        }
        print(f"{t.pdb}  {t.name}")
        for ch, d in inv[t.pdb]["chains"].items():
            print(f"    chain {ch:>2s}  {d['n_residues']:>5d} res  {d['seq_range']}  {d['comps']}")
        print(f"    ligand candidates: {inv[t.pdb]['ligand_candidates']}")
    with open(os.path.join(OUT, "inventory.json"), "w") as fh:
        json.dump(inv, fh, indent=1)
    print("\nwrote", os.path.join(OUT, "inventory.json"))


if __name__ == "__main__":
    main()

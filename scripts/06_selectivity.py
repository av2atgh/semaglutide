#!/usr/bin/env python3
"""Stage 6: counter-screen the survivors against GCGR, GIPR and GLP-2R.

The GLP-1R box is carried into each panel receptor by superposing the two
receptor chains, matched by a BLOSUM62 alignment of their CA sequences and
refined to the TM bundle. An earlier version superposed the peptide
N-terminal CA atoms instead, which is only valid for a box defined in a
peptide-bound frame: the orforglipron box comes from 6XOX, which has no
peptide, and the peptide fit mapped it 11-15 A outside the panel receptors, so
every compound docked into solvent and scored about zero. The box centre is now
checked against the receptor coordinates before anything is docked.

Selectivity is read from the engine score difference, not from fingerprint
recovery, which is not transferable between receptors.

  06_selectivity.py --from results/screen/controls_B --top 10 --tag sel_B
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import pandas as pd

from semaglutide import align, interface as IF, ligands as LG, screen as SN
from semaglutide import targets as T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")


BY_PDB = {t.pdb: t for t in T.PRIMARY}
# the box centre sits this far from the nearest receptor atom in its own frame;
# a mapped centre much further out is in solvent, not in the pocket
MAX_CENTRE_GAP = 8.0


def panel_box(center, size, source, panel):
    """Carry a docking box from the source receptor's frame into a panel's."""
    rec_a, _ = IF.split_target(source, os.path.join(STRUCT, f"{source.pdb}.cif.gz"))
    rec_b, _ = IF.split_target(panel, os.path.join(STRUCT, f"{panel.pdb}.cif.gz"))
    fn, fit, npair, ident = align.superpose_receptors(rec_a, rec_b)
    mapped = fn(center)[0]
    gap = align.nearest_atom(mapped, rec_b)
    if gap > MAX_CENTRE_GAP:
        raise SystemExit(
            f"{panel.pdb}: mapped box centre is {gap:.1f} A from the nearest "
            f"receptor atom (limit {MAX_CENTRE_GAP}); the box is in solvent, "
            f"not in a pocket. Superposition used {npair} pairs at "
            f"{100 * ident:.0f}% identity, fit {fit:.2f} A.")
    fit_info = dict(rmsd=round(fit, 2), pairs=npair,
                    identity=round(ident, 3), centre_gap=round(gap, 2))
    return [round(float(v), 2) for v in mapped], size, fit_info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from", dest="src", required=True, help="a results/screen/<tag> dir")
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--scores", default="scores.csv",
                    help="which ranked file in --from to take the top N from; "
                         "leads_nplike.csv keeps the synthetic contamination out")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--num-modes", type=int, default=5)
    ap.add_argument("--cpu", type=int, default=2)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    src = a.src if os.path.isabs(a.src) else os.path.join(ROOT, a.src)
    meta = json.load(open(os.path.join(src, "meta.json")))
    # a merged multi-shard dir nests the per-shard meta one level down
    if "box" not in meta and isinstance(meta.get("meta"), dict):
        meta = meta["meta"]
    if "box" not in meta:
        raise SystemExit(f"no docking box in {src}/meta.json")
    df = pd.read_csv(os.path.join(src, a.scores)).head(a.top)
    rows = [{"name": r["name"], "smiles": r["smiles"], "klass": r.get("klass", "")}
            for _, r in df.iterrows()]
    out = os.path.join(ROOT, "results", "selectivity", a.tag)
    os.makedirs(out, exist_ok=True)

    tab = df[["name", "dG", "composite"]].rename(
        columns={"dG": "dG_GLP1R", "composite": "composite_GLP1R"}).set_index("name")
    fits = {}
    for panel in T.PANEL:
        cif = os.path.join(STRUCT, f"{panel.pdb}.cif.gz")
        source = BY_PDB.get(meta.get("target"))
        if source is None:
            raise SystemExit(f"unknown source target {meta.get('target')!r}; "
                             "the box frame cannot be identified")
        center, size, fit = panel_box(meta["box"]["center"], meta["box"]["size"],
                                      source, panel)
        fits[panel.pdb] = fit
        print(f"\n{panel.pdb} {panel.name}: box {center} from {source.pdb} "
              f"({fit['pairs']} pairs, {100 * fit['identity']:.0f}% id, "
              f"TM fit {fit['rmsd']:.2f} A, centre {fit['centre_gap']:.1f} A "
              f"from protein)")
        # the panel structures are peptide bound, so there is no transferable
        # reference fingerprint: only the engine score is compared across receptors
        rec, _ = IF.split_target(panel, cif)
        site = dict(rec=rec, ref_fp={}, hotspots=[], ref_mol=None, ref_feats=None,
                    ref_contacts=[], n_ref_contacts=0,
                    box={"center": center, "size": size})
        rec_pdb = LG.receptor_pdb(panel, cif, out)
        pdf, _ = SN.screen_rows(rec_pdb, site, rows, os.path.join(out, f"poses_{panel.pdb}"),
                                tag=f"{a.tag}_{panel.pdb}", exhaustiveness=a.exhaustiveness,
                                num_modes=a.num_modes, cpu=a.cpu, seed=a.seed,
                                keep_poses=False)
        if not len(pdf):
            continue
        tab[f"dG_{panel.pdb}"] = pdf.set_index("name")["dG"]
        tab[f"delta_{panel.pdb}"] = tab[f"dG_{panel.pdb}"] - tab["dG_GLP1R"]

    tab.to_csv(os.path.join(out, "selectivity.csv"))
    json.dump({"source": a.src, "ca_fit_rmsd": fits}, open(os.path.join(out, "meta.json"), "w"),
              indent=1)
    print("\npositive delta = weaker at the off-target = selective for GLP-1R\n")
    print(tab.to_string(float_format=lambda v: f"{v:.2f}"))
    print("->", out)


if __name__ == "__main__":
    main()

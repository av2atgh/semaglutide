#!/usr/bin/env python3
"""Stage 6: counter-screen the survivors against GCGR, GIPR and GLP-2R.

The GLP-1R box is carried into each panel receptor by superposing the peptide
N-terminal CA atoms (semaglutide 7-12 onto the panel agonist's first six
residues), which is frame-to-frame and needs no receptor sequence alignment;
the fit RMSD is reported with the result. Selectivity is read from the engine
score difference, not from fingerprint recovery, which is not transferable
between receptors.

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
SEMA_SPAN = (7, 12)


def panel_box(center, size, source=T.SEMAGLUTIDE_FULL, panel=None, span=(1, 6)):
    cif_a = os.path.join(STRUCT, f"{source.pdb}.cif.gz")
    cif_b = os.path.join(STRUCT, f"{panel.pdb}.cif.gz")
    _, lig_a = IF.split_target(source, cif_a)
    _, lig_b = IF.split_target(panel, cif_b)
    fn, fit = align.transform_between(lig_a, SEMA_SPAN, lig_b, span)
    return [round(float(v), 2) for v in fn(center)[0]], size, fit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from", dest="src", required=True, help="a results/screen/<tag> dir")
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--num-modes", type=int, default=5)
    ap.add_argument("--cpu", type=int, default=2)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    src = a.src if os.path.isabs(a.src) else os.path.join(ROOT, a.src)
    meta = json.load(open(os.path.join(src, "meta.json")))
    df = pd.read_csv(os.path.join(src, "scores.csv")).head(a.top)
    rows = [{"name": r["name"], "smiles": r["smiles"], "klass": r.get("klass", "")}
            for _, r in df.iterrows()]
    out = os.path.join(ROOT, "results", "selectivity", a.tag)
    os.makedirs(out, exist_ok=True)

    tab = df[["name", "dG", "composite"]].rename(
        columns={"dG": "dG_GLP1R", "composite": "composite_GLP1R"}).set_index("name")
    fits = {}
    for panel in T.PANEL:
        cif = os.path.join(STRUCT, f"{panel.pdb}.cif.gz")
        center, size, fit = panel_box(meta["box"]["center"], meta["box"]["size"], panel=panel)
        fits[panel.pdb] = fit
        print(f"\n{panel.pdb} {panel.name}: box {center} (CA fit RMSD {fit:.2f} A)")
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

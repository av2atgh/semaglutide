#!/usr/bin/env python3
"""Stage 7: does a lead prefer the active receptor conformation?

Docking is not agonism -- caveat 1 of the site B report. Nothing in the screen
separates an agonist from an antagonist or a non-functional binder. This stage
is the cheapest computational handle on that gap: a compound that stabilises
the active state should score better against an active-state structure than
against an inactive one, and an inverse agonist should do the reverse.

    statepref = mean(dG_inactive) - dG_active      (kcal/mol)

dG is an affinity, so it is more negative for a better binder; a compound that
prefers the active conformation therefore scores a *positive* statepref. The
sign follows the counter-screen's convention, where a positive delta likewise
means the off-target is the weaker of the two.

Active state   6XOX, the orforglipron complex the screen was built on.
Inactive state 5VEW and 5VEX, GLP-1R TMD with the negative allosteric
               modulators PF-06372222 (97Y) and NNC0640 (97V).

Three things about those two structures decide the design of this stage.

1. They are TMD-only constructs beginning at residue 136, so the receptor
   N-terminal wall of the orforglipron pocket is absent: Ser31 and Trp33, and
   Trp33 alone carries 42 of the 322 units of reference fingerprint weight and
   two of the 14 hotspot bits. ECL1 also breaks, losing Met204, Tyr205 and
   Met233. Five of the 23 contact residues and 18% of the fingerprint weight
   are simply not there.

   A dG measured against a pocket missing a wall, differenced against a dG
   measured against a complete one, reports the missing wall and not the
   change of state. So the active structure is truncated to the residues the
   inactive ones resolve, and all three receptors are docked with the same
   residues present. The truncation makes every absolute dG weaker than the
   screen's; the difference is the observable here and the truncation cancels
   from it.

2. The constructs are thermostabilised and carry nine point mutations
   relative to 6XOX within the common residue range (193, 196, 225, 271, 317,
   318, 346, 347, 361). None is a site B contact residue, but 196 and 225 are
   each one position from one, so part of any measured difference is mutation
   rather than conformation. This stage cannot separate the two.

3. T4 lysozyme is fused into the construct, numbered 1002-1161. It is removed.

The NAMs themselves are 25-28 A from the mapped box centre, a different site,
and the receptors are docked apo.

The term is kept only if it discriminates, which is the rule that dropped
shape overlap (AUC 0.536) and hotspot recall (0.620) from the composite and
kept dG (0.836) and fingerprint recovery (0.747). Labels are measured: GLP-1R
agonists from the ChEMBL cAMP assays, and inverse agonists from the 39.5k
PubChem qHTS in inhibition mode (CHEMBL2114788) that the calibration set
deliberately excludes. The two label sets barely overlap in mass -- agonists
average 706 Da against the inverse agonists' 398 -- so they are matched
nearest-neighbour by molecular weight inside the overlap window, and
statepref against mass is reported as a control. A per-compound difference
cancels the assay's size bias to first order, which is the reason this term
can be read at all.

  07_statepref.py --tag statepref --shard 0/1
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

from semaglutide import align, interface as IF, ligands as LG, screen as SN
from semaglutide import struct as ST, targets as T
from semaglutide.library import enrichment, properties, standardize

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")

ACTIVE = T.ORFORGLIPRON
INACTIVE = [T.NAM_PF06372222, T.NAM_NNC0640]
#: the box centre must land this close to a receptor atom in the mapped frame
MAX_CENTRE_GAP = 8.0
#: T4 lysozyme and anything else numbered outside the receptor
FUSION_FROM = 1000
#: mass window where the agonist and inverse-agonist sets actually overlap
MW_WINDOW = (450.0, 730.0)
N_PER_CLASS = 50
HTS_ASSAY = "CHEMBL2114788"


# --- receptors --------------------------------------------------------------

def residue_letters(rec):
    """{residue number: one-letter code} for the resolved amino acids."""
    m = (rec.atom == "CA") & np.isin(rec.comp, list(align.AA3))
    s = rec.select(m)
    o = np.argsort(s.seq)
    seq, comp = s.seq[o], s.comp[o]
    keep = np.ones(len(seq), bool)
    keep[1:] = seq[1:] != seq[:-1]
    return {int(n): align.AA3[c] for n, c in zip(seq[keep], comp[keep])}


def receptor_atoms(target):
    """Receptor chain, protein only, fusion partner removed."""
    at = ST.read_cif(os.path.join(STRUCT, f"{target.pdb}.cif.gz"))
    at = at.select(at.chain == target.receptor_chain)
    at = at.select(at.group == "ATOM")
    at = at.select(~np.isin(at.comp, list(set(ST.SOLVENT) | set(ST.LIPIDS))))
    return at.select(at.seq < FUSION_FROM)


def common_residues(targets):
    """Residue numbers resolved in every one of the receptors."""
    maps = [residue_letters(receptor_atoms(t)) for t in targets]
    common = set(maps[0])
    for m in maps[1:]:
        common &= set(m)
    mism = sorted(r for r in common if len({m[r] for m in maps}) > 1)
    return sorted(common), mism, maps


def truncated_receptor_pdb(target, keep, outdir):
    at = receptor_atoms(target)
    at = at.select(np.isin(at.seq, list(keep)))
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f"{target.pdb}_trunc_receptor.pdb")
    return ST.write_pdb(at, path), at


def mapped_box(center, size, rec_a, rec_b, pdb):
    fn, fit, npair, ident = align.superpose_receptors(rec_a, rec_b)
    m = fn(np.asarray(center))[0]
    gap = align.nearest_atom(m, rec_b)
    if gap > MAX_CENTRE_GAP:
        raise SystemExit(
            f"{pdb}: mapped box centre is {gap:.1f} A from the nearest receptor "
            f"atom (limit {MAX_CENTRE_GAP}); that is solvent, not a pocket. "
            f"Superposition used {npair} pairs at {100 * ident:.0f}% identity, "
            f"fit {fit:.2f} A.")
    return ([round(float(v), 2) for v in m], list(size),
            dict(rmsd=round(fit, 2), pairs=npair, identity=round(ident, 3),
                 centre_gap=round(gap, 2)))


# --- compounds --------------------------------------------------------------

def dockable(p):
    return (250 <= p["mw"] <= 950 and 18 <= p["heavy"] <= 68 and p["rotb"] <= 14)


def agonist_rows():
    df = pd.read_csv(os.path.join(ROOT, "data", "ligands", "chembl_glp1r.csv"))
    df = df[(df.label == 1) & df.mw.between(*MW_WINDOW)
            & df.heavy.between(18, 68) & (df.rotb <= 14)]
    df = df.sort_values("potency_nM").drop_duplicates("smiles")
    return df


def inverse_agonist_pool():
    import gzip
    recs = json.load(gzip.open(os.path.join(
        ROOT, "data", "ligands", "chembl_glp1r_raw.json.gz"), "rt"))
    best = {}
    for r in recs:
        if r.get("assay_chembl_id") != HTS_ASSAY:
            continue
        if r.get("activity_comment") != "active" or not r.get("canonical_smiles"):
            continue
        mol = standardize(Chem.MolFromSmiles(r["canonical_smiles"]))
        if mol is None or Chem.GetFormalCharge(mol) != 0:
            continue
        p = properties(mol)
        if not dockable(p) or not (MW_WINDOW[0] <= p["mw"] <= MW_WINDOW[1]):
            continue
        can = Chem.MolToSmiles(mol)
        v = float(r["standard_value"])
        if can not in best or v < best[can][0]:
            best[can] = (v, r["molecule_chembl_id"], p)
    return best


def match_by_mw(ago, pool, n):
    """Nearest-neighbour MW match, each inverse agonist used at most once."""
    cand = sorted(pool.items(), key=lambda kv: kv[1][2]["mw"])
    mws = np.array([v[2]["mw"] for _, v in cand])
    used, pairs = set(), []
    for _, a in ago.iterrows():
        d = np.abs(mws - a.mw)
        for j in np.argsort(d):
            if j in used:
                continue
            used.add(int(j))
            smi, (pot, cid, p) = cand[j]
            pairs.append((a, dict(name=cid, smiles=smi, klass="inverse_agonist",
                                  label=0, potency_nM=pot, mw=p["mw"])))
            break
        if len(pairs) >= n:
            break
    return pairs


#: the counter-screen output names the leads but carries no structures
LEAD_SMILES = os.path.join(ROOT, "results", "screen", "coconut_B",
                           "leads_nplike.csv")


def lead_rows(path, top, smiles_csv=LEAD_SMILES):
    df = pd.read_csv(path)
    col = "name" if "name" in df.columns else df.columns[0]
    names = [str(x) for x in df[col].head(top)]
    if "smiles" not in df.columns:
        src = pd.read_csv(smiles_csv).drop_duplicates("name").set_index("name")
        missing = [n for n in names if n not in src.index]
        if missing:
            raise SystemExit(f"no structure for {len(missing)} lead(s): "
                             f"{missing[:5]} -- looked in {smiles_csv}")
        smi = {n: src.at[n, "smiles"] for n in names}
    else:
        smi = dict(zip(names, df["smiles"].head(top)))
    return [{"name": n, "smiles": smi[n], "klass": "lead", "label": -1}
            for n in names]


def build_rows(leads_csv, top):
    ago = agonist_rows()
    pool = inverse_agonist_pool()
    print(f"agonists in {MW_WINDOW[0]:.0f}-{MW_WINDOW[1]:.0f} Da: {len(ago)}; "
          f"inverse-agonist pool: {len(pool)}", flush=True)
    pairs = match_by_mw(ago, pool, N_PER_CLASS)
    rows, dmw = [], []
    for a, inv in pairs:
        rows.append(dict(name=str(a["name"]), smiles=a["smiles"],
                         klass="agonist", label=1,
                         potency_nM=float(a["potency_nM"]), mw=float(a["mw"])))
        rows.append(inv)
        dmw.append(abs(inv["mw"] - float(a["mw"])))
    print(f"matched {len(pairs)} pairs; |dMW| mean {np.mean(dmw):.1f} "
          f"median {np.median(dmw):.1f} max {np.max(dmw):.1f} Da", flush=True)
    rows += lead_rows(leads_csv, top)
    return rows, float(np.mean(dmw))


# --- scoring ----------------------------------------------------------------

def spearman(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3:
        return float("nan")
    ra = pd.Series(a[m]).rank().to_numpy()
    rb = pd.Series(b[m]).rank().to_numpy()
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="statepref")
    ap.add_argument("--leads", default="results/selectivity/sel_B/selectivity.csv")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--shard", default="0/1", help="i/n slice of the compounds")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--num-modes", type=int, default=5)
    ap.add_argument("--cpu", type=int, default=2)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    i, n = (int(x) for x in a.shard.split("/"))
    out = os.path.join(ROOT, "results", "statepref",
                       a.tag + ("" if n == 1 else f"_{i}-of-{n}"))
    os.makedirs(out, exist_ok=True)

    targets = [ACTIVE] + INACTIVE
    keep, mism, maps = common_residues(targets)
    ref = json.load(open(os.path.join(ROOT, "results", "reference",
                                      f"{ACTIVE.pdb}.json")))
    contacts = [int("".join(c for c in r.split(":")[1] if c.isdigit()))
                for r in ref["tmd_contacts"] + ref["ecd_contacts"]]
    lost = sorted(set(contacts) - set(keep))
    print(f"common resolved residues: {len(keep)} ({min(keep)}-{max(keep)})")
    print(f"site B contact residues lost to the truncation: {lost}")
    print(f"construct mismatches inside the common range: {mism}")

    recs, rec_pdbs, boxes, fits = {}, {}, {}, {}
    _, act_atoms = truncated_receptor_pdb(ACTIVE, keep, out)
    for t in targets:
        path, at = truncated_receptor_pdb(t, keep, out)
        recs[t.pdb], rec_pdbs[t.pdb] = at, path
    for t in targets:
        if t.pdb == ACTIVE.pdb:
            boxes[t.pdb] = (list(ref["box"]["center"]), list(ref["box"]["size"]))
            fits[t.pdb] = dict(rmsd=0.0, pairs=len(keep), identity=1.0,
                               centre_gap=round(align.nearest_atom(
                                   np.asarray(ref["box"]["center"]), act_atoms), 2))
        else:
            c, s, f = mapped_box(ref["box"]["center"], ref["box"]["size"],
                                 act_atoms, recs[t.pdb], t.pdb)
            boxes[t.pdb], fits[t.pdb] = (c, s), f
        f = fits[t.pdb]
        print(f"{t.pdb} {t.name}: box {boxes[t.pdb][0]} "
              f"({f['pairs']} pairs, {100 * f['identity']:.0f}% id, "
              f"TM fit {f['rmsd']:.2f} A, centre {f['centre_gap']:.1f} A "
              f"from protein)", flush=True)

    rows, dmw = build_rows(
        a.leads if os.path.isabs(a.leads) else os.path.join(ROOT, a.leads), a.top)
    meta_rows = pd.DataFrame(rows).set_index("name")
    rows = rows[i::n]
    print(f"shard {i}/{n}: {len(rows)} compounds x {len(targets)} receptors "
          f"= {len(rows) * len(targets)} dockings", flush=True)

    tab = pd.DataFrame(index=[r["name"] for r in rows])
    for t in targets:
        center, size = boxes[t.pdb]
        site = dict(rec=recs[t.pdb], ref_fp={}, hotspots=[], ref_mol=None,
                    ref_feats=None, ref_contacts=[], n_ref_contacts=0,
                    box={"center": center, "size": size})
        print(f"\n--- docking into {t.pdb} ---", flush=True)
        pdf, _ = SN.screen_rows(rec_pdbs[t.pdb], site, rows,
                                os.path.join(out, f"poses_{t.pdb}"),
                                tag=f"{a.tag}_{t.pdb}",
                                exhaustiveness=a.exhaustiveness,
                                num_modes=a.num_modes, cpu=a.cpu, seed=a.seed,
                                keep_poses=False)
        if len(pdf):
            tab[f"dG_{t.pdb}"] = pdf.set_index("name")["dG"]

    cols = [f"dG_{t.pdb}" for t in INACTIVE if f"dG_{t.pdb}" in tab.columns]
    if cols and f"dG_{ACTIVE.pdb}" in tab.columns:
        tab["dG_inactive"] = tab[cols].mean(axis=1)
        tab["statepref"] = tab["dG_inactive"] - tab[f"dG_{ACTIVE.pdb}"]
    for c in ("klass", "label", "mw", "potency_nM"):
        if c in meta_rows.columns:
            tab[c] = meta_rows[c].reindex(tab.index)
    tab.index.name = "name"
    tab.to_csv(os.path.join(out, "statepref.csv"))

    meta = dict(tag=a.tag, shard=[i, n], active=ACTIVE.pdb,
                inactive=[t.pdb for t in INACTIVE],
                common_residues=len(keep), residue_range=[min(keep), max(keep)],
                contacts_lost=lost, construct_mismatches=mism,
                boxes={k: dict(center=v[0], size=v[1]) for k, v in boxes.items()},
                fits=fits, mw_match_mean_abs=round(dmw, 1),
                n_compounds=len(rows))
    json.dump(meta, open(os.path.join(out, "meta.json"), "w"), indent=1)

    if "statepref" in tab.columns:
        lab = tab[tab.label.isin([0, 1])].dropna(subset=["statepref"])
        if len(lab) and lab.label.nunique() == 2:
            # positive statepref = prefers active = the agonist expectation
            stats = enrichment(lab.label.values, lab.statepref.values)
            auc = stats.get("roc_auc", float("nan"))
            print(f"\n=== STATEPREF {i}/{n} ===")
            print(f"agonists {int((lab.label == 1).sum())}, inverse agonists "
                  f"{int((lab.label == 0).sum())}")
            print(f"mean statepref: agonists "
                  f"{lab[lab.label == 1].statepref.mean():+.2f}, inverse "
                  f"{lab[lab.label == 0].statepref.mean():+.2f} kcal/mol")
            print(f"ROC AUC (prefers active -> agonist): {auc:.3f}  "
                  f"EF10% {stats.get('ef_10', float('nan')):.2f}")
            print(f"control, statepref vs MW Spearman: "
                  f"{spearman(lab.statepref, lab.mw):+.3f}")
    print(f"\nwrote {out}/statepref.csv")


if __name__ == "__main__":
    main()

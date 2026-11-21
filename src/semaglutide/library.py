"""Natural-product libraries: loading, filtering, decoys, NP-likeness.

Library files are not versioned in the repo (they are large and externally
owned); ``scripts/10_fetch_libraries.py`` documents and downloads them into
data/libraries/. Any file with one SMILES per line, or a CSV with a smiles
column, works.
"""

from __future__ import annotations

import gzip
import os
import sys

import numpy as np
from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

SOURCES = {
    # name: (url, note)
    "coconut": ("https://coconut.naturalproducts.net/download",
                "COCONUT 2: ~700k curated natural products (SMILES dump)"),
    "lotus": ("https://zenodo.org/records/5794106",
              "LOTUS: natural products with taxonomic provenance"),
    "npass": ("https://bidd.group/NPASS/download.php",
              "NPASS: natural products with species and activity records"),
    "cmaup": ("https://bidd.group/CMAUP/download.html",
              "CMAUP: plant metabolites with targets"),
    "foodb": ("https://foodb.ca/downloads",
              "FooDB: food constituents (dietary reachability)"),
}

# screening window for a semaglutide-like / orforglipron-like pocket filler
FILTERS = dict(mw=(250, 750), clogp=(-1.0, 7.0), hbd=(0, 6), hba=(0, 12),
               tpsa=(0, 180), rotb=(0, 12), rings=(1, 8), heavy=(18, 55))

_NP = None


def np_scorer():
    """RDKit contrib natural-product likeness model (Ertl 2008)."""
    global _NP
    if _NP is None:
        sys.path.append(os.path.join(RDConfig.RDContribDir, "NP_Score"))
        import npscorer  # noqa: E402

        _NP = (npscorer, npscorer.readNPModel())
    return _NP


def np_likeness(mol):
    try:
        mod, model = np_scorer()
        return float(mod.scoreMol(mol, model))
    except Exception:
        return float("nan")


_UNCHARGER = rdMolStandardize.Uncharger()
_LARGEST = rdMolStandardize.LargestFragmentChooser()


def standardize(mol):
    if mol is None:
        return None
    try:
        mol = _LARGEST.choose(mol)
        mol = rdMolStandardize.Cleanup(mol)
        mol = _UNCHARGER.uncharge(mol)
        Chem.SanitizeMol(mol)
        return mol
    except Exception:
        return None


def properties(mol):
    return dict(
        mw=Descriptors.MolWt(mol), clogp=Descriptors.MolLogP(mol),
        hbd=Descriptors.NumHDonors(mol), hba=Descriptors.NumHAcceptors(mol),
        tpsa=Descriptors.TPSA(mol), rotb=Descriptors.NumRotatableBonds(mol),
        rings=rdMolDescriptors.CalcNumRings(mol), heavy=mol.GetNumHeavyAtoms(),
        csp3=rdMolDescriptors.CalcFractionCSP3(mol),
        stereo=rdMolDescriptors.CalcNumAtomStereoCenters(mol),
        formal_charge=Chem.GetFormalCharge(mol),
    )


def passes(props, filters=None):
    f = filters or FILTERS
    return all(f[k][0] <= props[k] <= f[k][1] for k in f if k in props)


def iter_smiles(path, smiles_col=None, limit=None):
    """Yield (smiles, name) from .smi/.txt/.csv(.gz)."""
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        head = fh.readline()
        sep = "," if ("," in head and str(path).rstrip(".gz").endswith(".csv")) else None
        cols = [c.strip().lower() for c in (head.split(sep) if sep else head.split())]
        si, ni = 0, 1
        if any(c in ("smiles", "canonical_smiles", "smi") for c in cols):
            si = next(i for i, c in enumerate(cols)
                      if c in ("smiles", "canonical_smiles", "smi"))
            ni = next((i for i, c in enumerate(cols)
                       if c in ("id", "name", "identifier", "coconut_id", "np_id")), None)
        else:  # no header: first line is data
            fh.seek(0)
        if smiles_col is not None:
            si = smiles_col
        for k, line in enumerate(fh):
            parts = line.rstrip("\n").split(sep) if sep else line.split()
            if len(parts) <= si:
                continue
            name = parts[ni] if (ni is not None and len(parts) > ni) else f"{os.path.basename(path)}:{k}"
            yield parts[si], name
            if limit and k + 1 >= limit:
                break


def load_filtered(path, filters=None, limit=None, dedupe=True, with_np=True):
    """Standardize, filter and dedupe a library file. Returns list of dicts."""
    seen, out = set(), []
    for smi, name in iter_smiles(path, limit=limit):
        mol = standardize(Chem.MolFromSmiles(smi))
        if mol is None:
            continue
        can = Chem.MolToSmiles(mol)
        if dedupe:
            if can in seen:
                continue
            seen.add(can)
        p = properties(mol)
        if not passes(p, filters):
            continue
        rec = dict(name=name, smiles=can, **p)
        if with_np:
            rec["np_score"] = np_likeness(mol)
        out.append(rec)
    return out


# --- property-matched decoys (assay calibration) ---------------------------

DECOY_KEYS = ("mw", "clogp", "hbd", "hba", "rotb", "formal_charge")
DECOY_TOL = dict(mw=25.0, clogp=1.0, hbd=1, hba=2, rotb=2, formal_charge=0)


def property_decoys(actives, pool, n_per_active=25, max_sim=0.35, seed=0):
    """DUD-E style decoys: property matched to each active, topologically distant.

    Property matching is vectorised and fingerprints are computed only for
    candidates that already match on properties (and cached), which is what
    keeps this from dominating the run: a naive loop fingerprints the whole
    pool once per active.
    """
    from rdkit import DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    rng = np.random.default_rng(seed)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    a_fps = [gen.GetFingerprint(Chem.MolFromSmiles(a["smiles"])) for a in actives]

    props = {k: np.array([c.get(k, np.nan) for c in pool], dtype=float)
             for k in DECOY_KEYS}
    smiles = np.array([c["smiles"] for c in pool], dtype=object)
    fp_cache, used, chosen = {}, set(), []

    for a in actives:
        ok = np.ones(len(pool), dtype=bool)
        for k in DECOY_KEYS:
            ok &= np.abs(props[k] - float(a.get(k, np.nan))) <= DECOY_TOL[k]
        idx = np.where(ok)[0]
        rng.shuffle(idx)
        got = 0
        for j in idx:
            if got >= n_per_active:
                break
            smi = smiles[j]
            if smi in used:
                continue
            fp = fp_cache.get(j)
            if fp is None:
                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    continue
                fp = fp_cache[j] = gen.GetFingerprint(mol)
            if max(DataStructs.BulkTanimotoSimilarity(fp, a_fps)) > max_sim:
                continue
            used.add(smi)
            chosen.append(dict(pool[j], decoy_for=a["name"], label=0))
            got += 1
    return chosen


def enrichment(labels, scores, fractions=(0.01, 0.05, 0.1)):
    """ROC AUC and enrichment factors; labels 1 = active."""
    labels = np.asarray(labels)
    scores = np.asarray(scores, dtype=float)
    ok = np.isfinite(scores)
    labels, scores = labels[ok], scores[ok]
    order = np.argsort(-scores)
    lab = labels[order]
    n, na = len(lab), labels.sum()
    out = {"n": int(n), "n_active": int(na)}
    if na == 0 or na == n:
        return out
    tp = np.cumsum(lab)
    fp = np.cumsum(1 - lab)
    tpr, fpr = tp / na, fp / (n - na)
    out["roc_auc"] = float(np.trapezoid(tpr, fpr))
    for f in fractions:
        k = max(int(round(f * n)), 1)
        out[f"ef_{int(f*100)}"] = float((lab[:k].sum() / k) / (na / n))
    return out

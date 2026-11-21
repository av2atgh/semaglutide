#!/usr/bin/env python3
"""Measure docking throughput against worker count and scheduler priority.

On Apple silicon `nice` does not merely lower priority, it moves the process to
background QoS, which parks it on the efficiency cores: quiet and slow. So the
ladder tests both axes, workers and priority, and reports ligands per minute so
the cost of staying quiet is explicit.

Each step gives every worker the same ligands, so the steps are comparable.

  16_bench_workers.py                      # the default ladder
  16_bench_workers.py --steps 2x2n 3x2 4x2 # workers x cpu, trailing n = nice
"""

import argparse
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

import pandas as pd

from semaglutide import dock, ligands as LG, targets as T

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
STRUCT = os.path.join(ROOT, "data", "structures")
WORK = os.path.join(ROOT, "results", "bench")
DEFAULT_STEPS = ["1x2n", "2x2n", "2x2", "3x2", "4x2"]
LIGANDS = ["danuglipron", "quercetin", "berberine"]


def load_avg():
    out = subprocess.run(["uptime"], capture_output=True, text=True).stdout
    return out.split("load averages:")[-1].split()[0].strip().rstrip(",")


def prepare(target, n_lig):
    os.makedirs(WORK, exist_ok=True)
    cif = os.path.join(STRUCT, f"{target.pdb}.cif.gz")
    rec = LG.receptor_pdb(target, cif, WORK)
    from semaglutide import interface as IF

    _, lig = IF.split_target(target, cif)
    box = IF.ligand_box(lig, pad=5.0)
    ctl = pd.read_csv(os.path.join(ROOT, "data", "ligands", "controls.csv"))
    sel = ctl[ctl["name"].isin(LIGANDS)].head(n_lig)
    paths = []
    for _, r in sel.iterrows():
        mol = LG.prepare_3d(r["smiles"], name=r["name"], seed=7)
        p = os.path.join(WORK, f"bench_{r['name'].replace(' ', '_')}.sdf")
        LG.write_sdf([mol], p)
        paths.append(p)
    return rec, box, paths


def worker(rec, box, paths, cpu, exh, out_prefix, seed=7):
    t0 = time.time()
    for i, p in enumerate(paths):
        dock.dock(rec, p, box["center"], box["size"], f"{out_prefix}_{i}.sdf",
                  exhaustiveness=exh, num_modes=3, cpu=cpu, seed=seed)
    return time.time() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default="6XOX")
    ap.add_argument("--steps", nargs="*", default=DEFAULT_STEPS)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--ligands", type=int, default=2)
    ap.add_argument("--nice", type=int, default=15)
    ap.add_argument("--worker", default=None, help=argparse.SUPPRESS)
    a = ap.parse_args()

    target = T.BY_PDB[a.target.upper()]
    rec, box, paths = prepare(target, a.ligands)

    if a.worker:  # child mode: dock the ligand set, print the elapsed time
        cpu, pref = a.worker.split(":")
        el = worker(rec, box, paths, int(cpu), a.exhaustiveness,
                    os.path.join(WORK, f"w{pref}"))
        print(f"{el:.1f}")
        return

    print(f"benchmark on {target.pdb}, {len(paths)} ligands/worker, "
          f"exhaustiveness {a.exhaustiveness}")
    print(f"{'step':>6s} {'workers':>7s} {'cpu':>4s} {'prio':>6s} "
          f"{'wall s':>7s} {'lig/min':>8s} {'load after':>11s}")
    rows = []
    for step in a.steps:
        nice = step.endswith("n")
        w, c = (int(v) for v in step.rstrip("n").split("x"))
        cmd = [sys.executable, "-I", os.path.abspath(__file__), "--target", a.target,
               "--exhaustiveness", str(a.exhaustiveness), "--ligands", str(a.ligands)]
        procs, t0 = [], time.time()
        for k in range(w):
            c2 = cmd + ["--worker", f"{c}:{step}_{k}"]
            if nice:
                c2 = ["nice", "-n", str(a.nice)] + c2
            procs.append(subprocess.Popen(c2, stdout=subprocess.DEVNULL,
                                          stderr=subprocess.DEVNULL))
        for p in procs:
            p.wait()
        wall = time.time() - t0
        rate = 60.0 * w * len(paths) / wall
        la = load_avg()
        rows.append(dict(step=step, workers=w, cpu=c, nice=nice, wall_s=wall,
                         ligands_per_min=rate, load_after=la))
        print(f"{step:>6s} {w:>7d} {c:>4d} {'nice' if nice else 'normal':>6s} "
              f"{wall:>7.1f} {rate:>8.2f} {la:>11s}")
    json.dump(rows, open(os.path.join(WORK, "bench_workers.json"), "w"), indent=1)

    best = max(rows, key=lambda r: r["ligands_per_min"])
    print(f"\nfastest: {best['step']} at {best['ligands_per_min']:.2f} lig/min")
    for r in rows:
        n1200 = 1200 / r["ligands_per_min"] / 60
        print(f"  {r['step']:>6s}: 1200 ligands in {n1200:5.1f} h, "
              f"2100 (both sites) in {2100/r['ligands_per_min']/60:5.1f} h")
    print("->", os.path.join(WORK, "bench_workers.json"))


if __name__ == "__main__":
    main()

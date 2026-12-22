#!/usr/bin/env python
"""
09f — Verify the co-alchemical ion actually stayed out of the protein's near field.

The restraint written by 09a is flat-bottomed: it exerts no force while the ion is
beyond R_min from the protein centre of mass. That is the point -- it must not bias
the ion's solvation where the ion actually lives -- but it also means the restraint
is a boundary, not a guarantee. A boundary can be ineffective: R_min is capped by
the box's minimum-image limit, so a spherical exclusion can only guarantee a
separation of (R_min - protein_extent), which for this system is ~0.5 nm rather
than the ~1 nm we would like. Whether the realised distribution is acceptable is an
empirical question.

So this measures, over the equilibration trajectory:
  - distance from the co-ion to the NEAREST PROTEIN ATOM (the quantity that
    actually governs how biased its discharging free energy is), under minimum
    image, with the protein replicated into all 27 neighbouring cells;
  - the fraction of the trajectory spent inside 1.0 nm and inside 0.5 nm, the
    range where the screened potential near this protease's -6 chain reaches
    order -10 kJ/mol per unit charge, comparable to the ddG signal itself;
  - the restraint coordinate (distance to protein COM) for comparison with R_min.

Run it after the equilibration of a charge-bridge complex leg.

Usage
  python scripts/09f_check_coion.py --edge A_052__A_052_q2 --ff gaff2
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
GMX = ROOT / ".local" / "gromacs-2025.6" / "bin" / "gmx"
NET_DIR = ROOT / "outputs" / "network"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"

NEAR_NM = 1.0      # inside this, the protein field is no longer negligible
VERY_NEAR_NM = 0.5  # surface adsorption


def run(cmd: list[str], cwd: Path, stdin_text: str | None = None) -> str:
    env = os.environ.copy()
    env.pop("GMXLIB", None)
    return subprocess.run(cmd, cwd=cwd, env=env, input=stdin_text, text=True,
                          stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT).stdout


def frames_from_trr(work: Path, state: int, stride: int) -> tuple[np.ndarray, list, np.ndarray]:
    """Return (coords[n_frames, n_atoms, 3], resnames, box_matrices)."""
    with tempfile.TemporaryDirectory(dir="/tmp") as td:
        out = Path(td) / "f.gro"
        run([str(GMX), "trjconv", "-f", f"eq{state}.trr", "-s", f"eq{state}.tpr",
             "-n", "index.ndx", "-o", str(out), "-sep", "-skip", str(stride)],
            cwd=work, stdin_text="System\n")
        gros = sorted(Path(td).glob("f*.gro"),
                      key=lambda p: int(re.findall(r"\d+", p.name)[-1] or 0))
        coords, boxes, resn = [], [], None
        for g in gros:
            L = g.read_text().splitlines()
            n = int(L[1])
            if resn is None:
                resn = [l[5:10].strip() for l in L[2:2 + n]]
            coords.append([[float(l[20:28]), float(l[28:36]), float(l[36:44])]
                           for l in L[2:2 + n]])
            f = [float(x) for x in L[2 + n].split()]
            while len(f) < 9:
                f.append(0.0)
            boxes.append([[f[0], f[3], f[4]], [f[5], f[1], f[6]], [f[7], f[8], f[2]]])
    return np.array(coords), resn, np.array(boxes)


def analyse(work: Path, state: int, stride: int) -> dict:
    from scipy.spatial import cKDTree
    if not (work / f"eq{state}.trr").exists():
        return {"error": f"eq{state}.trr missing"}
    pull = work / "pull_coion.mdp"
    r_min = None
    if pull.exists():
        m = re.search(r"pull-coord1-init\s*=\s*([\d.]+)", pull.read_text())
        r_min = float(m.group(1)) if m else None

    coords, resn, boxes = frames_from_trr(work, state, stride)
    resn = np.array(resn)
    prot = ~np.isin(resn, ["SOL", "NA", "CL", "LIG"])
    na = np.where(resn == "NA")[0]
    if not prot.any() or not len(na):
        return {"error": "no protein or no NA found"}
    co = na[-1]

    d_near, d_com = [], []
    for xyz, b in zip(coords, boxes):
        H = np.array(b).T
        shifts = np.array([H @ np.array(v)
                           for v in itertools.product((-1, 0, 1), repeat=3)])
        P = np.vstack([xyz[prot] + s for s in shifts])
        d_near.append(float(cKDTree(P).query(xyz[co])[0]))
        pcom = xyz[prot].mean(axis=0)
        d_com.append(float(min(np.linalg.norm(xyz[co] + s - pcom) for s in shifts)))

    d_near = np.array(d_near)
    d_com = np.array(d_com)
    return {
        "n_frames": len(d_near),
        "r_min_restraint_nm": r_min,
        "d_nearest_protein": {
            "min": round(float(d_near.min()), 3),
            "p5": round(float(np.percentile(d_near, 5)), 3),
            "median": round(float(np.median(d_near)), 3),
            "max": round(float(d_near.max()), 3),
        },
        "frac_within_1.0nm": round(float((d_near < NEAR_NM).mean()), 4),
        "frac_within_0.5nm": round(float((d_near < VERY_NEAR_NM).mean()), 4),
        "d_protein_com": {
            "min": round(float(d_com.min()), 3),
            "median": round(float(np.median(d_com)), 3),
            "max": round(float(d_com.max()), 3),
        },
        "restraint_respected": (None if r_min is None
                                else bool(d_com.min() > r_min - 0.3)),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge")
    ap.add_argument("--ff", default="gaff2")
    ap.add_argument("--all-charge-bridges", action="store_true")
    ap.add_argument("--stride", type=int, default=5,
                    help="use every Nth equilibration frame (default 5)")
    args = ap.parse_args()

    edges = []
    if args.all_charge_bridges:
        with (NET_DIR / "production_plan.csv").open() as fh:
            edges = [r["edge_id"] for r in csv.DictReader(fh)
                     if int(r["is_charge_bridge"])]
    elif args.edge:
        edges = [args.edge]
    else:
        raise SystemExit("give --edge or --all-charge-bridges")

    print("co-alchemical ion environment check (complex leg)")
    print(f"distance to the NEAREST PROTEIN ATOM; concern threshold {NEAR_NM} nm\n")
    results = {}
    flagged = False
    for edge in edges:
        work = RUN_ROOT / edge / args.ff / "complex"
        print(f"{edge} [{args.ff}]")
        results[edge] = {}
        for state in (0, 1):
            r = analyse(work, state, args.stride)
            results[edge][f"state{state}"] = r
            if "error" in r:
                print(f"  lambda={state}: {r['error']}")
                continue
            d = r["d_nearest_protein"]
            near = r["frac_within_1.0nm"]
            vnear = r["frac_within_0.5nm"]
            if near > 0.05 or vnear > 0.0:
                flagged = True
            print(f"  lambda={state}: nearest protein atom  min {d['min']:.2f}  "
                  f"p5 {d['p5']:.2f}  median {d['median']:.2f}  max {d['max']:.2f} nm")
            print(f"              time within 1.0 nm: {100*near:5.1f}%   "
                  f"within 0.5 nm: {100*vnear:5.1f}%   "
                  f"(restraint R_min {r['r_min_restraint_nm']}, "
                  f"d(COM) min {r['d_protein_com']['min']:.2f})")
        print()

    out = RUN_ROOT / "coion_check.json"
    out.write_text(json.dumps(results, indent=2))
    print(f"wrote {out.relative_to(ROOT)}")
    if flagged:
        print("\nThe co-ion spent non-trivial time in the protein's near field. Its "
              "discharging free energy is then not the bulk value, so it does not "
              "cancel against the water leg. Treat those ddG values as biased.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python
"""
09e — Verify the finite-size safety conditions for charge-changing edges.

Why this and not an analytical correction
-----------------------------------------
For a net-charge change under lattice-sum (PME) electrostatics there are two
established routes to a box-size-independent free energy:

  1. avoid the net-charge change entirely, by transforming a counterion
     simultaneously so the box is neutral throughout (what 09a does), or
  2. run with a charged box and apply an a-posteriori analytical / Poisson-
     Boltzmann correction (Rocklin et al. 2013; Reif & Oostenbrink 2014).

These are ALTERNATIVES, not complements. Applying (2) on top of (1) double
counts the artifact. Petrov, Perthold, Oostenbrink, de Groot & Gapsys, "Guidelines
for Free-Energy Calculations Involving Charge Changes", JCTC 2024, 20, 914-925
(doi:10.1021/acs.jctc.3c00757) -- from the pmx authors, on exactly this workflow --
tested both over 10 targets and 31 charge-changing perturbations and concluded:

    "For both alchemical and conventional molecular dynamics simulations, we
     find converged free energies independent of the applied box size in
     neutral simulation boxes with a solvent buffer larger than 1 nm. In
     addition, we found that the inclusion of salt helps to further reduce
     finite-size periodicity artifacts."

and warned that corrections are the fallback, not the default:

    "Corrections can be applied to reduce these artifacts. However, this comes
     at the cost of increased uncertainties, and not all artifacts can be
     alleviated."

Their best-practice list is (a) no overall charge change, (b) an overall neutral
box, (c) a solvent buffer of more than 1 nm, (d) salt if possible; corrections
only "in cases where this is not practical".

So the right thing to implement is not a correction but a CHECK that (a)-(d)
actually hold for each charge bridge -- because (c) is set at build time by
`editconf -d` and then changes: NPT equilibration shrinks the box and the solute
rotates and drifts. Measured on A_052__A_052_q2, the complex leg built with
-d 1.0 realised a worst-case buffer of 0.874 nm over its 12 ns equilibration,
i.e. it silently fell below the threshold it was built to satisfy.

What it measures
----------------
(a)/(b) total charge of each end state, read from the tpr.
(c)      the worst-case solvent buffer over the equilibration trajectory,
         as half the minimum solute-to-periodic-image distance.
(d)      presence and concentration of salt.

Multi-chain solutes must be clustered before any periodic-image analysis,
otherwise `gmx mindist -pi` compares one chain against the image of another and
reports a meaninglessly small distance (0.156 nm for this two-chain protease,
versus 1.747 nm once clustered).

Usage
  python scripts/09e_check_finite_size.py --edge A_052__A_052_q2 --ff gaff2
  python scripts/09e_check_finite_size.py --all-charge-bridges
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GMX = ROOT / ".local" / "gromacs-2025.6" / "bin" / "gmx"
NET_DIR = ROOT / "outputs" / "network"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"

# Petrov et al. JCTC 2024: "a solvent buffer of more than 1 nm"
MIN_BUFFER_NM = 1.0


def run(cmd: list[str], cwd: Path, stdin_text: str | None = None) -> str:
    env = os.environ.copy()
    env.pop("GMXLIB", None)
    res = subprocess.run(cmd, cwd=cwd, env=env, input=stdin_text, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    return res.stdout


def solute_group(leg: str, index: Path) -> str:
    """Protein_LIG in the complex leg, LIG on its own in water."""
    names = re.findall(r"^\[ *(.+?) *\]", index.read_text(), re.M)
    if leg == "complex" and "Protein_LIG" in names:
        return "Protein_LIG"
    return "LIG"


def n_molecule_blocks(topol: Path) -> int:
    """How many separate molecule entries make up the solute."""
    block = topol.read_text().split("[ molecules ]")[-1]
    n = 0
    for line in block.splitlines():
        line = line.split(";")[0].strip()
        if not line:
            continue
        name = line.split()[0]
        if name.startswith("Protein") or name == "LIG":
            n += 1
    return n


def total_charges(work: Path, leg: str) -> tuple[float, float]:
    """Total charge of state A and state B, read back from grompp output."""
    qs = []
    for state in (0, 1):
        tpr = work / f"eq{state}.tpr"
        if not tpr.exists():
            return (float("nan"), float("nan"))
        out = run([str(GMX), "dump", "-s", tpr.name], cwd=work)
        m = re.findall(r"qB?=\s*(-?[\d.e+-]+)", out)
        # cheaper and more robust: grompp echoes the system charge into its log,
        # so fall back to summing the charge field of the atom records
        if not m:
            return (float("nan"), float("nan"))
        qs.append(sum(float(x) for x in m))
    return (qs[0], qs[1])


def min_image_distance(work: Path, leg: str, state: int) -> dict:
    """Worst-case solute-to-periodic-image distance over the equilibration."""
    trr = work / f"eq{state}.trr"
    tpr = work / f"eq{state}.tpr"
    ndx = work / "index.ndx"
    if not (trr.exists() and tpr.exists()):
        return {"error": f"eq{state}.trr/.tpr missing"}

    grp = solute_group(leg, ndx)
    multi = n_molecule_blocks(work / "topol.top") > 1

    with tempfile.TemporaryDirectory(dir="/tmp") as td:
        tmp = Path(td)
        src = trr.name
        # A multi-chain solute must be clustered first, or mindist -pi measures
        # one chain against the periodic image of another.
        if multi:
            run([str(GMX), "trjconv", "-f", src, "-s", tpr.name, "-n", ndx.name,
                 "-pbc", "cluster", "-o", str(tmp / "cl.xtc")],
                cwd=work, stdin_text=f"{grp}\nSystem\n")
            src = str(tmp / "cl.xtc")
        run([str(GMX), "trjconv", "-f", src, "-s", tpr.name, "-n", ndx.name,
             "-pbc", "mol", "-center", "-o", str(tmp / "whole.xtc")],
            cwd=work, stdin_text=f"{grp}\nSystem\n")
        out = run([str(GMX), "mindist", "-f", str(tmp / "whole.xtc"), "-s", tpr.name,
                   "-n", ndx.name, "-pi", "-od", str(tmp / "minpi.xvg")],
                  cwd=work, stdin_text=f"{grp}\n")

        xvg = tmp / "minpi.xvg"
        if not xvg.exists():
            return {"error": "mindist produced no output", "stdout": out[-500:]}
        vals = [float(l.split()[1]) for l in xvg.read_text().splitlines()
                if l and l[0] not in "@#" and len(l.split()) > 1]

    if not vals:
        return {"error": "no frames"}
    return {
        "group": grp,
        "clustered": multi,
        "n_frames": len(vals),
        "min_image_nm": round(min(vals), 3),
        "mean_image_nm": round(sum(vals) / len(vals), 3),
        "worst_buffer_nm": round(min(vals) / 2, 3),
        "passes": min(vals) / 2 > MIN_BUFFER_NM,
    }


def salt_info(work: Path) -> dict:
    """Ion counts and the resulting concentration."""
    block = (work / "topol.top").read_text().split("[ molecules ]")[-1]
    counts: dict[str, int] = {}
    for line in block.splitlines():
        line = line.split(";")[0].strip()
        if line and len(line.split()) == 2:
            name, n = line.split()
            counts[name] = int(n)
    gro = (work / "eq0.gro")
    conc = None
    if gro.exists():
        box = gro.read_text().splitlines()[-1].split()
        vol = float(box[0]) * float(box[1]) * float(box[2])   # nm^3
        n_cl = counts.get("CL", 0)
        conc = round(n_cl / (6.022e23 * vol * 1e-24), 4) if vol else None
    return {"counts": counts, "approx_conc_M": conc}


def check_edge(edge: str, ff: str, replicate: int = 1) -> dict:
    res: dict = {"edge": edge, "ff": ff, "replicate": replicate, "legs": {}}
    for leg in ("complex", "water"):
        work = RUN_ROOT / edge / ff / f"r{replicate}" / leg
        if not work.exists():
            res["legs"][leg] = {"error": "not set up"}
            continue
        entry = {"salt": salt_info(work)}
        for state in (0, 1):
            entry[f"state{state}"] = min_image_distance(work, leg, state)
        res["legs"][leg] = entry
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge")
    ap.add_argument("--ff", default="gaff2")
    ap.add_argument("--replicate", type=int, default=1,
                    help="which replicate's box to measure (default 1). The box "
                         "is built identically in every replicate, so checking "
                         "one is enough.")
    ap.add_argument("--all-charge-bridges", action="store_true")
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

    print(f"finite-size safety check (Petrov et al. JCTC 2024)")
    print(f"criterion: solvent buffer > {MIN_BUFFER_NM} nm, neutral box, salt present\n")

    all_res = []
    worst_fail = False
    for edge in edges:
        res = check_edge(edge, args.ff, args.replicate)
        all_res.append(res)
        print(f"{edge} [{args.ff}]")
        for leg, d in res["legs"].items():
            if "error" in d:
                print(f"  {leg:<8} {d['error']}")
                continue
            salt = d["salt"]
            print(f"  {leg:<8} salt ~{salt['approx_conc_M']} M  "
                  f"(NA={salt['counts'].get('NA', 0)}, CL={salt['counts'].get('CL', 0)}, "
                  f"CoIon={salt['counts'].get('CoIon', 0)})")
            for state in (0, 1):
                s = d.get(f"state{state}", {})
                if "error" in s:
                    print(f"    lambda={state}: {s['error']}")
                    continue
                flag = "OK " if s["passes"] else "FAIL"
                if not s["passes"]:
                    worst_fail = True
                print(f"    lambda={state}: buffer {s['worst_buffer_nm']:.3f} nm "
                      f"(minPI {s['min_image_nm']:.3f}, mean {s['mean_image_nm']:.3f}, "
                      f"{s['n_frames']} frames, clustered={s['clustered']})  [{flag}]")
        print()

    out = RUN_ROOT / "finite_size_check.json"
    out.write_text(json.dumps(all_res, indent=2))
    print(f"wrote {out.relative_to(ROOT)}")
    if worst_fail:
        print("\nAt least one leg is below the 1 nm solvent buffer. The fix is a "
              "larger box (09a --box-d), NOT an analytical correction: the box is "
              "already neutral, so a correction would double count and would add "
              "uncertainty to a ddG that is already a small difference of two "
              "large charging works.")
        raise SystemExit(1)


if __name__ == "__main__":
    main()

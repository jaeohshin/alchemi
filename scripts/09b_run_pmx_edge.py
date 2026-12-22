#!/usr/bin/env python
"""
09b — Run the pmx non-equilibrium switching protocol for one edge, both legs.

Per leg (complex, water):
  1. equilibrium MD at each end state (init-lambda 0 and 1), writing full-precision
     frames with velocities,
  2. N switching runs in each direction started from those frames
     (A->B driven by delta-lambda = +1/nsteps, B->A by -1/nsteps),
  3. pmx analyse over the forward/reverse dH/dl files -> dG for that leg.

Then  ddG = dG(complex) - dG(water)  in kJ/mol, reported also in kcal/mol.

Sampling comes from the edge's tier in outputs/network/production_plan.csv, so the
measured wall time is representative of what the full map would cost.

Usage
  python scripts/09b_run_pmx_edge.py --edge A_023__A_050 --ff gaff2
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GMX = ROOT / ".local" / "gromacs-2025.6" / "bin" / "gmx"
PMX = ROOT / ".local" / "alchemi_env" / "bin" / "pmx"
CFG_DIR = ROOT / "configs"
NET_DIR = ROOT / "outputs" / "network"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"

DT_PS = 0.002


def run(cmd: list[str], cwd: Path, stdin_text: str | None = None, quiet: bool = True) -> str:
    env = os.environ.copy()
    env.pop("GMXLIB", None)
    res = subprocess.run(cmd, cwd=cwd, env=env, input=stdin_text, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        raise RuntimeError(f"{' '.join(str(c) for c in cmd[:3])} failed:\n{res.stdout[-3000:]}")
    return res.stdout


def write_mdp(template: Path, out: Path, subs: dict[str, str]) -> None:
    text = template.read_text()
    for k, v in subs.items():
        text = text.replace(k, v)
    out.write_text(text)


def tc_groups(leg: str) -> tuple[str, str, str]:
    """(tc-grps, tau-t, ref-t) — the water leg has no protein group to couple separately."""
    if leg == "complex":
        return "Protein_LIG Water_and_ions", "0.5     0.5", "298.15  298.15"
    return "System", "0.5", "298.15"


def fix_tc(mdp: Path, leg: str) -> None:
    grps, tau, ref = tc_groups(leg)
    text = mdp.read_text().replace("TCGRPS", grps)
    text = re.sub(r"^tau-t\s*=.*$", f"tau-t                   = {tau}", text, flags=re.M)
    text = re.sub(r"^ref-t\s*=.*$", f"ref-t                   = {ref}", text, flags=re.M)
    mdp.write_text(text)


def gpu_mdrun(deffnm: str, work: Path, ntomp: int) -> None:
    run([str(GMX), "mdrun", "-deffnm", deffnm, "-ntmpi", "1", "-ntomp", str(ntomp),
         "-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-pin", "on"], cwd=work)


def equilibrate(work: Path, leg: str, state: int, eq_ns: float, n_frames: int,
                ntomp: int) -> Path:
    """Run equilibrium MD at one end state; return the trajectory with velocities."""
    tag = f"eq{state}"
    if (work / f"{tag}.trr").exists():
        print(f"      {tag}: already present, reusing")
        return work / f"{tag}.trr"
    nsteps = int(eq_ns * 1000 / DT_PS)
    # discard the first 20% as further equilibration, then take n_frames evenly
    nstframe = max(1, int(nsteps * 0.8) // n_frames)
    mdp = work / f"{tag}.mdp"
    write_mdp(CFG_DIR / "pmx_eq.mdp", mdp,
              {"NSTEPS": str(nsteps), "INITLAMBDA": str(state), "NSTFRAME": str(nstframe)})
    fix_tc(mdp, leg)
    run([str(GMX), "grompp", "-f", mdp.name, "-c", "em.gro", "-r", "em.gro",
         "-p", "topol.top", "-n", "index.ndx", "-o", f"{tag}.tpr", "-maxwarn", "4"], cwd=work)
    t0 = time.time()
    gpu_mdrun(tag, work, ntomp)
    print(f"      {tag}: {eq_ns} ns in {(time.time() - t0) / 60:.1f} min")
    return work / f"{tag}.trr"


def extract_frames(work: Path, state: int, n_frames: int) -> list[Path]:
    """Split the equilibrium trajectory into per-frame .gro files (with velocities)."""
    fdir = work / f"frames{state}"
    if fdir.exists():
        shutil.rmtree(fdir)
    fdir.mkdir()
    run([str(GMX), "trjconv", "-f", f"../eq{state}.trr", "-s", f"../eq{state}.tpr",
         "-o", "frame.gro", "-sep", "-vel", "yes"], cwd=fdir, stdin_text="System\n")
    frames = sorted(fdir.glob("frame*.gro"), key=lambda p: int(re.findall(r"\d+", p.name)[-1]))
    # the equilibrium run writes n_frames+1 (t=0 included); drop t=0, keep the last n
    return frames[-n_frames:]


def switch_runs(work: Path, leg: str, direction: str, frames: list[Path],
                switch_ps: int, ntomp: int) -> list[Path]:
    """Drive lambda across the full range from each starting frame."""
    nsteps = int(switch_ps / DT_PS)
    init_lambda, delta = ("0", f"{1.0 / nsteps:.10f}") if direction == "AB" \
        else ("1", f"{-1.0 / nsteps:.10f}")
    sdir = work / f"switch{direction}"
    sdir.mkdir(exist_ok=True)
    mdp = sdir / "switch.mdp"
    write_mdp(CFG_DIR / "pmx_switch.mdp", mdp,
              {"NSTEPS": str(nsteps), "INITLAMBDA": init_lambda, "DELTALAMBDA": delta})
    fix_tc(mdp, leg)

    dhdls: list[Path] = []
    t0 = time.time()
    for i, frame in enumerate(frames):
        out = sdir / f"dhdl{i}.xvg"
        if out.exists():
            dhdls.append(out)
            continue
        run([str(GMX), "grompp", "-f", "switch.mdp", "-c", str(frame.resolve()),
             "-r", str(frame.resolve()), "-p", "../topol.top", "-n", "../index.ndx",
             "-o", f"s{i}.tpr", "-maxwarn", "4"], cwd=sdir)
        run([str(GMX), "mdrun", "-s", f"s{i}.tpr", "-deffnm", f"s{i}",
             "-dhdl", f"dhdl{i}.xvg", "-ntmpi", "1", "-ntomp", str(ntomp),
             "-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-pin", "on"], cwd=sdir)
        for junk in (f"s{i}.tpr", f"s{i}.log", f"s{i}.edr", f"s{i}.trr", f"s{i}.gro",
                     f"s{i}.cpt", f"s{i}_prev.cpt", f"s{i}.xtc"):
            (sdir / junk).unlink(missing_ok=True)
        dhdls.append(out)
        if (i + 1) % 20 == 0 or i + 1 == len(frames):
            el = time.time() - t0
            print(f"      switch {direction}: {i + 1}/{len(frames)} "
                  f"({el / 60:.1f} min, {el / (i + 1):.1f} s/switch)")
    return dhdls


def analyse(work: Path, fwd: list[Path], rev: list[Path]) -> dict:
    out = run([str(PMX), "analyse",
               "-fA", *[str(p) for p in fwd], "-fB", *[str(p) for p in rev],
               "-o", "results.txt", "-w", "wplot.png", "-b", "1000", "-t", "298.15"],
              cwd=work)
    (work / "analyse.stdout").write_text(out)
    text = (work / "results.txt").read_text()
    res: dict = {"raw": text}
    # pmx writes e.g.  "  BAR: dG =     3.47 kJ/mol"
    #                  "  BAR: Std Err (bootstrap)  =     2.12 kJ/mol"
    #                  "  JARZ: dG Mean    =     3.47 kJ/mol"
    for key, dg_pat in (
        ("BAR", r"^\s*BAR: dG\s*=\s*(-?[\d.]+)"),
        ("CGI", r"^\s*CGI: dG\s*=\s*(-?[\d.]+)"),
        ("JARZ", r"^\s*JARZ: dG Mean\s*=\s*(-?[\d.]+)"),
    ):
        m = re.search(dg_pat, text, re.M)
        if not m:
            continue
        entry = {"dG_kJ": float(m.group(1))}
        e = re.search(rf"^\s*{key}: Std Err \(bootstrap\)\s*=\s*([\d.]+)", text, re.M)
        if e is None and key == "JARZ":
            e = re.search(r"^\s*JARZ: Std Err Forward \(bootstrap\)\s*=\s*([\d.]+)", text, re.M)
        entry["err_kJ"] = float(e.group(1)) if e else float("nan")
        res[key] = entry

    # BAR Conv is the forward/reverse work-overlap diagnostic: ~1.0 means the two
    # work distributions cross cleanly and the estimate is trustworthy.
    m = re.search(r"^\s*BAR: Conv\s*=\s*(-?[\d.]+)", text, re.M)
    if m:
        res["BAR_convergence"] = float(m.group(1))
    # Crooks Gaussian-overlap sanity from the KS test
    res["ks_ok"] = text.count("KS-Test Ok")
    return res


def run_leg(edge_id: str, ff: str, leg: str, plan: dict, ntomp: int) -> dict:
    work = RUN_ROOT / edge_id / ff / leg
    if not (work / "em.gro").exists():
        raise SystemExit(f"{work} not set up — run 09a_setup_pmx_edge.py first")
    n_frames = int(plan["n_switches"])
    switch_ps = int(plan["switch_ps"])
    eq_ns = float(plan["equil_ns"])

    print(f"    leg: {leg}  ({n_frames} switches x {switch_ps} ps, {eq_ns} ns equilibration)")
    t0 = time.time()
    for state in (0, 1):
        equilibrate(work, leg, state, eq_ns, n_frames, ntomp)
    frames_a = extract_frames(work, 0, n_frames)
    frames_b = extract_frames(work, 1, n_frames)
    fwd = switch_runs(work, leg, "AB", frames_a, switch_ps, ntomp)
    rev = switch_runs(work, leg, "BA", frames_b, switch_ps, ntomp)
    res = analyse(work, fwd, rev)
    res["wall_hours"] = round((time.time() - t0) / 3600, 3)
    res["n_switches"] = n_frames
    print(f"    leg {leg} done in {res['wall_hours']:.2f} h: "
          f"BAR dG = {res.get('BAR', {}).get('dG_kJ', float('nan')):.2f} kJ/mol")
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge", required=True)
    ap.add_argument("--ff", default="gaff2", choices=("gaff2", "openff230"))
    ap.add_argument("--ntomp", type=int, default=8)
    # smoke-test overrides: run the identical code path at a scale that finishes in
    # minutes, so pipeline bugs surface before hours of GPU time are committed
    ap.add_argument("--switches", type=int, help="override n_switches")
    ap.add_argument("--switch-ps", type=int, help="override switch_ps")
    ap.add_argument("--equil-ns", type=float, help="override equil_ns")
    args = ap.parse_args()

    plan = {r["edge_id"]: r for r in csv.DictReader((NET_DIR / "production_plan.csv").open())}
    if args.edge not in plan:
        raise SystemExit(f"unknown edge {args.edge}")
    p = dict(plan[args.edge])
    for key, val in (("n_switches", args.switches), ("switch_ps", args.switch_ps),
                     ("equil_ns", args.equil_ns)):
        if val is not None:
            p[key] = str(val)
            print(f"  OVERRIDE {key} = {val}")
    print(f"edge {args.edge} [{args.ff}]  tier {p['tier']}  "
          f"charge_bridge={p['is_charge_bridge']}")

    t0 = time.time()
    results = {leg: run_leg(args.edge, args.ff, leg, p, args.ntomp)
               for leg in ("complex", "water")}

    summary = {
        "edge_id": args.edge, "ff": args.ff, "tier": p["tier"],
        "is_charge_bridge": int(p["is_charge_bridge"]),
        "n_switches": int(p["n_switches"]), "switch_ps": int(p["switch_ps"]),
        "equil_ns": float(p["equil_ns"]),
        "legs": {k: {kk: vv for kk, vv in v.items() if kk != "raw"}
                 for k, v in results.items()},
        "total_wall_hours": round((time.time() - t0) / 3600, 3),
    }
    for est in ("BAR", "CGI", "JARZ"):
        if est in results["complex"] and est in results["water"]:
            ddg_kj = results["complex"][est]["dG_kJ"] - results["water"][est]["dG_kJ"]
            err_kj = (results["complex"][est]["err_kJ"] ** 2
                      + results["water"][est]["err_kJ"] ** 2) ** 0.5
            summary[f"ddG_{est}_kJ"] = round(ddg_kj, 3)
            summary[f"ddG_{est}_kcal"] = round(ddg_kj / 4.184, 3)
            summary[f"ddG_{est}_err_kcal"] = round(err_kj / 4.184, 3)

    out = RUN_ROOT / args.edge / args.ff / "edge_summary.json"
    out.write_text(json.dumps(summary, indent=2))
    print(f"\n{'=' * 64}")
    print(f"edge {args.edge} [{args.ff}] — {summary['total_wall_hours']:.2f} h total")
    if "ddG_BAR_kcal" in summary:
        print(f"  ddG (BAR)  = {summary['ddG_BAR_kcal']:+.3f} "
              f"+- {summary['ddG_BAR_err_kcal']:.3f} kcal/mol")
    for est in ("CGI", "JARZ"):
        if f"ddG_{est}_kcal" in summary:
            print(f"  ddG ({est}) = {summary[f'ddG_{est}_kcal']:+.3f} kcal/mol")
    print(f"  wrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()

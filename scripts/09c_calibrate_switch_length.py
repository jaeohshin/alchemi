#!/usr/bin/env python
"""
09c — Calibrate the complex-leg switch length against work-distribution asymmetry.

The tier-A pilot (A_023__A_050, 80 x 50 ps) showed a converged water leg but a
marginal complex leg:

                    fwd std    rev std   ratio   hysteresis   BAR Conv
    complex          12.31       5.63     2.19      37.5        0.22
    water             5.09       4.46     1.14       9.4        0.02

A forward work distribution much wider than the reverse means the switch is too
fast in that direction. Slower switching dissipates less, so the fix is a longer
complex-leg switch -- but "longer" has to be measured, not guessed, because the
cost is linear in switch length and the whole production map pays it.

This script re-runs *only the switching stage* for one leg at a given switch
length, reusing an existing edge's equilibrium trajectories, so the comparison
isolates switch length: same edge, same equilibration, same frames.

Results go to outputs/pmx_runs/_calibration/<edge>_<leg>_<ps>ps/ so the original
run's results.txt is left untouched.

Usage
  python scripts/09c_calibrate_switch_length.py --edge A_023__A_050 --leg complex \
      --switch-ps 100 --switches 80
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# reuse 09b's helpers rather than duplicating the mdp/mdrun plumbing
_spec = importlib.util.spec_from_file_location(
    "pmx_edge", ROOT / "scripts" / "09b_run_pmx_edge.py")
_m = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_m)

CAL_ROOT = ROOT / "outputs" / "pmx_runs" / "_calibration"


def stage(edge: str, ff: str, leg: str, switch_ps: int,
          replicate: int = 1) -> Path:
    """Build a calibration working dir that reuses the source leg's equilibration."""
    src = ROOT / "outputs" / "pmx_runs" / edge / ff / f"r{replicate}" / leg
    if not src.exists():
        raise SystemExit(f"{src} does not exist")
    for state in (0, 1):
        if not (src / f"eq{state}.gro").exists():
            raise SystemExit(
                f"{src}/eq{state}.gro missing — the source equilibration did not "
                f"finish, so its trajectory cannot be reused")
        if not (src / f"eq{state}.trr").exists():
            raise SystemExit(
                f"{src}/eq{state}.trr missing — the run finished and 09g's "
                f"housekeeping deleted the trajectory. Rerun that edge with "
                f"--keep-raw, or run this calibration before the run is tidied.")

    work = CAL_ROOT / f"{edge}_{ff}_r{replicate}_{leg}_{switch_ps}ps"
    work.mkdir(parents=True, exist_ok=True)
    # symlink the inputs: the trajectories are ~67 MB each and are read-only here
    for name in ("topol.top", "index.ndx", "eq0.trr", "eq1.trr",
                 "eq0.tpr", "eq1.tpr"):
        link = work / name
        if not link.exists():
            link.symlink_to((src / name).resolve())
    for extra in src.glob("*.itp"):
        link = work / extra.name
        if not link.exists():
            link.symlink_to(extra.resolve())
    return work


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge", required=True)
    ap.add_argument("--ff", default="gaff2")
    ap.add_argument("--leg", default="complex", choices=("complex", "water"))
    ap.add_argument("--switch-ps", type=int, required=True)
    ap.add_argument("--switches", type=int, default=80)
    ap.add_argument("--replicate", type=int, default=1,
                    help="which replicate's equilibration to reuse (default 1)")
    ap.add_argument("--par", type=int, default=8)
    ap.add_argument("--ntomp", type=int, default=2)
    args = ap.parse_args()

    if not _m.mps_running():
        raise SystemExit("CUDA MPS is not running — "
                         "start it with: source scripts/00d_mps.sh start")

    work = stage(args.edge, args.ff, args.leg, args.switch_ps, args.replicate)
    print(f"calibration: {args.edge} [{args.ff}] r{args.replicate} {args.leg} leg "
          f"@ {args.switch_ps} ps x {args.switches} switches", flush=True)
    print(f"  working dir: {work}", flush=True)

    t0 = time.time()
    frames_a = _m.extract_frames(work, 0, args.switches)
    frames_b = _m.extract_frames(work, 1, args.switches)
    print(f"  frames: {len(frames_a)} / {len(frames_b)}", flush=True)

    fwd = _m.switch_runs(work, args.leg, "AB", frames_a, args.switch_ps,
                         args.ntomp, args.par)
    rev = _m.switch_runs(work, args.leg, "BA", frames_b, args.switch_ps,
                         args.ntomp, args.par)
    res = _m.analyse(work, fwd, rev)
    wall = (time.time() - t0) / 3600

    summary = {k: v for k, v in res.items() if k != "raw"}
    summary.update({"edge": args.edge, "ff": args.ff, "leg": args.leg,
                    "replicate": args.replicate,
                    "switch_ps": args.switch_ps, "n_switches": args.switches,
                    "wall_hours": round(wall, 3)})
    (work / "calibration.json").write_text(json.dumps(summary, indent=2))

    print(f"\n  {args.switch_ps} ps  ({wall:.2f} h)", flush=True)
    print(f"    work fwd = {summary.get('work_fwd_mean_kJ')} "
          f"+- {summary.get('work_fwd_std_kJ')} kJ/mol", flush=True)
    print(f"    work rev = {summary.get('work_rev_mean_kJ')} "
          f"+- {summary.get('work_rev_std_kJ')} kJ/mol", flush=True)
    print(f"    std ratio = {summary.get('work_std_ratio')}   "
          f"hysteresis = {summary.get('hysteresis_kJ')} kJ/mol", flush=True)
    print(f"    BAR Conv = {summary.get('BAR_convergence')} "
          f"+- {summary.get('BAR_convergence_err')}  (0 is ideal)", flush=True)
    print(f"    BAR dG = {summary.get('BAR', {}).get('dG_kJ')} kJ/mol   "
          f"CGI dG = {summary.get('CGI', {}).get('dG_kJ')}   "
          f"KS ok = {summary.get('ks_ok')}/2", flush=True)


if __name__ == "__main__":
    main()

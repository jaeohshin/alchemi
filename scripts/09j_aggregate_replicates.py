#!/usr/bin/env python
"""
09j — Combine the independent replicates of one edge into a single ΔΔG.

Why this script exists at all, rather than just averaging in a notebook:

Baumann, Gapsys, de Groot & Mobley (J. Phys. Chem. B 2021, 125, 4241) show
that the *bootstrap* error of a single non-equilibrium run systematically
understates the real uncertainty, sometimes by a large factor, because it
resamples work values drawn from one pair of end-state trajectories and
therefore cannot see sampling that never happened -- a side chain that stayed
in one rotamer, a buried water that never entered. The spread *between*
independent replicates can see exactly that. So the replicate SD, not the
bootstrap error, is the number we report, and the two are compared here on
purpose: when the replicate spread is much larger than the bootstrap error,
that edge has a sampling problem, however tight its individual error bars look.

Gapsys et al. (Chem. Sci. 2020, 11, 1140) ran 3 replicates and measured a pmx
replicate spread of 2.36 kJ/mol; we follow the same count.

    .local/alchemi_env/bin/python scripts/09j_aggregate_replicates.py --edge <id>
    .local/alchemi_env/bin/python scripts/09j_aggregate_replicates.py --all

Writes <edge>/<ff>/edge_replicates.json and prints one line per edge.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
PLAN = ROOT / "outputs" / "network" / "production_plan.csv"

# The replicate SD is reported as the uncertainty. With n=3 it is itself a
# noisy estimate, so a Student-t factor is applied to the SEM when quoting a
# 95% interval: t(0.975, df=n-1).
T95 = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571}


def aggregate(edge: str, ff: str) -> dict | None:
    d = RUN_ROOT / edge / ff
    reps: dict[int, dict] = {}
    for sub in sorted(d.glob("r*")):
        if not sub.is_dir():
            continue
        try:
            n = int(sub.name[1:])
        except ValueError:
            continue
        f = sub / "edge_summary.json"
        if f.exists():
            try:
                reps[n] = json.loads(f.read_text())
            except json.JSONDecodeError:
                pass
    if not reps:
        return None

    order = sorted(reps)
    vals = [reps[n]["ddG_BAR_kcal"] for n in order]
    boot = [reps[n].get("ddG_BAR_err_kcal") or 0.0 for n in order]
    n = len(vals)
    mean = sum(vals) / n
    if n > 1:
        sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (n - 1))
        sem = sd / math.sqrt(n)
        ci95 = T95.get(n, 2.0) * sem
    else:
        sd = sem = ci95 = None

    boot_mean = sum(boot) / n if n else 0.0
    flags: list[str] = []
    if n < 3:
        flags.append(f"only {n} of 3 replicates finished — "
                     f"the spread is not yet an uncertainty estimate")
    if sd is not None and boot_mean > 0 and sd > 2.0 * boot_mean:
        flags.append(f"replicate SD {sd:.2f} exceeds twice the mean bootstrap "
                     f"error {boot_mean:.2f} kcal/mol — the per-run error bars "
                     f"understate the real uncertainty; this edge is sampling-"
                     f"limited, not statistics-limited")
    if sd is not None and sd > 1.0:
        flags.append(f"replicate SD {sd:.2f} kcal/mol is above the 1 kcal/mol "
                     f"scale the challenge is scored on")
    # Any QC flag raised in any replicate is carried up; a problem seen once is
    # a problem, and averaging must not hide it. The same flag in every
    # replicate is one finding about the edge, not three, so it is reported
    # once with the replicates that raised it -- and which replicates those
    # are matters: a flag in one run of three is noise to chase, a flag in all
    # three is a property of the edge.
    seen: dict[str, list[int]] = {}
    for i in order:
        for fl in (reps[i].get("qc") or {}).get("flags", []):
            seen.setdefault(fl, []).append(i)
    for fl, who in seen.items():
        tag = "all replicates" if len(who) == n > 1 else \
              ",".join(f"r{i}" for i in who)
        flags.append(f"{tag}: {fl}")

    # Per-leg diagnostics do not average meaningfully -- a BAR Conv of +0.6 in
    # one replicate and -0.6 in another is two sampling problems, not a clean
    # zero. The worst case over all replicates and both legs is carried up.
    worst = {"value": None, "leg": None, "replicate": None}
    ratios: list[float] = []
    for i in order:
        for leg, res in (reps[i].get("legs") or {}).items():
            c = res.get("BAR_convergence")
            if c is not None and (worst["value"] is None
                                  or abs(c) > abs(worst["value"])):
                worst = {"value": c, "leg": leg, "replicate": i}
            if leg == "complex" and res.get("work_std_ratio") is not None:
                ratios.append(res["work_std_ratio"])

    first = reps[order[0]]
    return {
        "edge_id": edge,
        "ff": ff,
        "tier": first.get("tier"),
        "is_charge_bridge": first.get("is_charge_bridge"),
        "n_replicates": n,
        "replicates": order,
        "ddG_per_replicate_kcal": {str(k): reps[k]["ddG_BAR_kcal"] for k in order},
        "bootstrap_err_per_replicate_kcal": {str(k): reps[k].get("ddG_BAR_err_kcal")
                                             for k in order},
        "ddG_mean_kcal": round(mean, 3),
        "ddG_sd_kcal": round(sd, 3) if sd is not None else None,
        "ddG_sem_kcal": round(sem, 3) if sem is not None else None,
        "ddG_ci95_kcal": round(ci95, 3) if ci95 is not None else None,
        "bootstrap_err_mean_kcal": round(boot_mean, 3),
        "total_wall_hours": round(sum(float(reps[k].get("total_wall_hours") or 0.0)
                                      for k in order), 3),
        "BAR_convergence_worst": worst,
        "complex_work_std_ratio_range": ([min(ratios), max(ratios)]
                                         if ratios else None),
        "flags": flags,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge")
    ap.add_argument("--ff", default="gaff2")
    ap.add_argument("--all", action="store_true",
                    help="every edge in the production plan, both force fields")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    jobs: list[tuple[str, str]] = []
    if args.all:
        with PLAN.open() as fh:
            for row in csv.DictReader(fh):
                for ff in ("gaff2", "openff230"):
                    jobs.append((row["edge_id"], ff))
    elif args.edge:
        jobs = [(args.edge, args.ff)]
    else:
        raise SystemExit("give --edge or --all")

    written = 0
    for edge, ff in jobs:
        agg = aggregate(edge, ff)
        if agg is None:
            continue
        out = RUN_ROOT / edge / ff / "edge_replicates.json"
        out.write_text(json.dumps(agg, indent=2) + "\n")
        written += 1
        if args.quiet:
            continue
        sd = agg["ddG_sd_kcal"]
        sd_s = f"± {sd:.2f}" if sd is not None else "(n=1)"
        print(f"{edge} [{ff}]  n={agg['n_replicates']}  "
              f"ddG = {agg['ddG_mean_kcal']:+.3f} {sd_s} kcal/mol  "
              f"(per-rep {', '.join(f'{v:+.2f}' for v in agg['ddG_per_replicate_kcal'].values())})")
        for fl in agg["flags"]:
            print(f"    ! {fl}")
    if not args.quiet:
        print(f"\n{written} edge/ff combination(s) aggregated")


if __name__ == "__main__":
    main()

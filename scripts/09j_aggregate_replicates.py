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


def _plan_row(edge: str) -> dict:
    try:
        for row in csv.DictReader(PLAN.open()):
            if row["edge_id"] == edge:
                return row
    except OSError:
        pass
    return {}


def off_plan(edge: str, s: dict) -> list[str]:
    """How this run's protocol departs from the plan, in words. Empty = baseline.

    REPLICATES OF DIFFERENT PROTOCOLS ARE NOT REPLICATES. This script used to
    glob r* and average whatever it found, and on 2026-12-23 that produced
    "A_020__A_050 [gaff2] n=6 ddG = +1.941 +- 1.89" from six runs belonging to
    three arms: two baseline, two with a 15 ns complex leg (section 5c), and
    two with --minimise-end-states (section 5j). Pooling them manufactures a
    scatter that no protocol has and hides the treatment each arm was built to
    measure. The arms are deliberate; the pooling was not.
    """
    row = _plan_row(edge)
    out = []
    want_eq = float(row["equil_ns"]) if row.get("equil_ns") else None
    for leg in ("complex", "water"):
        got = s.get(f"equil_ns_{leg}")
        if want_eq is not None and got is not None and float(got) != want_eq:
            out.append(f"{leg} equil {got} ns (plan {want_eq:g})")
    want_sw = int(row["switch_ps"]) if row.get("switch_ps") else None
    got_sw = s.get("switch_ps")
    if want_sw is not None and got_sw is not None and int(got_sw) != want_sw:
        out.append(f"switch {got_sw} ps (plan {want_sw})")
    want_n = int(row["n_switches"]) if row.get("n_switches") else None
    got_n = s.get("n_switches")
    if want_n is not None and got_n is not None and int(got_n) != want_n:
        out.append(f"{got_n} switches (plan {want_n})")
    # State-B minimisation is the planned protocol since 2026-12-24 (09a's
    # default), so the test is the reverse of what it was: until that day a
    # run WITH it was the treatment arm, and now a run WITHOUT it is the
    # earlier protocol. Left as it was, every production run from here on
    # would have been set aside as a treatment and the old runs quoted as the
    # edge.
    arm = s.get("state_b_minimised")
    if arm is None:
        out.append("arm unknown (no state_b_minimised; run 09q --apply)")
    elif not arm:
        out.append("no state-B minimisation (protocol before 2026-12-24)")
    if s.get("site_water"):
        out.append(f"pocket water placed at site {s['site_water']} (test)")
    label = run_label(s)
    if label:
        out.append(label)
    frac = discard_fraction(s)
    if frac is None:
        out.append("frame discard not recorded (run predates 2026-12-24)")
    elif abs(frac - PLAN_DISCARD) > 0.02:
        out.append(f"frames taken after the first {frac:.0%} "
                   f"(plan {PLAN_DISCARD:.0%})")
    return out


def run_label(s: dict) -> str | None:
    """A typed label for a run that cannot describe itself, or None.

    configs/run_labels.json, and that file says why it exists.
    """
    try:
        runs = json.loads((ROOT / "configs" / "run_labels.json").read_text())["runs"]
        return runs[f"{s['edge_id']}:{s['ff']}:r{s['replicate']}"]["label"]
    except Exception:
        return None


# The share of the end-state trajectory discarded before the first frame.
# 09b computes it as nsteps * 2 // 3 // n_frames; this is the same third.
PLAN_DISCARD = 1.0 / 3.0


def discard_fraction(s: dict) -> float | None:
    """What a run discarded: from its summary, else from the run directory.

    Runs finished by a 09b older than 2026-12-24 have no such field. Where the
    run directory still holds eq0.params.json the number is recovered from it;
    a run collected from the cluster without one stays unknown.
    """
    frac = s.get("frame_discard_fraction")
    if frac is not None:
        return float(frac)
    try:
        run = RUN_ROOT / s["edge_id"] / s["ff"] / f"r{s['replicate']}"
    except KeyError:
        return None
    for leg in ("complex", "water"):
        try:
            d = json.loads((run / leg / "eq0.params.json").read_text())
            return 1.0 - d["nstframe"] * d["n_frames"] / d["nsteps"]
        except Exception:
            continue
    return None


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

    # Keep the baseline arm and set the rest aside by name. Never pool.
    reps_all = dict(reps)
    variants = {n: off_plan(edge, s) for n, s in reps.items()}
    aside = {n: v for n, v in variants.items() if v}
    baseline = {n: s for n, s in reps.items() if not variants[n]}
    if not baseline:
        # No run of this edge was made under the plan's current settings, so
        # there is no number to quote. Until 2026-12-24 this fell back to
        # averaging whatever was there -- earlier-protocol runs and test arms
        # together -- with a flag saying so. But 09p reads ddG_mean_kcal and
        # ddG_err_kcal from this file and does not read flags, so the day the
        # protocol changed every edge in the network would have gone into a
        # submission as a pooled number from runs the plan no longer
        # describes. Return the record of what was set aside, and no number.
        first = reps_all[min(reps_all)]
        return {
            "edge_id": edge, "ff": ff, "tier": first.get("tier"),
            "is_charge_bridge": first.get("is_charge_bridge"),
            "n_replicates": 0, "replicates": [],
            "set_aside": {str(i): {"why": aside[i],
                                   "ddG_BAR_kcal": reps_all[i].get("ddG_BAR_kcal")}
                          for i in sorted(aside)},
            "ddG_per_replicate_kcal": {},
            "bootstrap_err_per_replicate_kcal": {},
            "ddG_mean_kcal": None, "ddG_err_kcal": None,
            "ddG_scatter_sd_kcal": None, "ddG_sd_kcal": None,
            "ddG_sem_kcal": None, "ddG_ci95_kcal": None,
            "bootstrap_err_mean_kcal": None, "total_wall_hours": 0.0,
            "BAR_convergence_worst": {"value": None, "leg": None,
                                      "replicate": None},
            "complex_work_std_ratio_range": None,
            "flags": [f"no run under the plan's current settings; "
                      f"{len(aside)} run(s) set aside and nothing quoted"],
        }
    reps = baseline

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

    # The uncertainty ON THE MEAN, which is what every downstream test needs
    # and what the edge should be quoted with. Two estimates of it exist and
    # neither dominates: the replicate SEM sees everything the bootstrap
    # cannot, but at n = 3 it is barely an estimate (the 95% interval on
    # s/sigma at df = 2 runs from 0.16 to 1.92), while the bootstrap is tight
    # but blind to anything that differs between replicates. Take the larger
    # and move on. The replicate SD stays in the output, but as the scatter it
    # is -- sqrt(n) too large to be an uncertainty on the mean, and reported
    # under its own name so it is not mistaken for one.
    err_from_boot = boot_mean / math.sqrt(n) if n else None
    cands = [x for x in (sem, err_from_boot) if x is not None]
    err = max(cands) if cands else None

    flags: list[str] = []
    for i in sorted(aside):
        v = reps_all[i].get("ddG_BAR_kcal")
        shown = f"ddG {v:+.3f} kcal/mol, " if isinstance(v, (int, float)) else ""
        flags.append(f"r{i} is NOT a replicate of this number — "
                     f"{'; '.join(aside[i])} — {shown}set aside")
    if not baseline:
        flags.append("NO replicate ran the planned protocol: every run of this "
                     "edge is a treatment arm, so the number above is one "
                     "treatment, not this edge")
    if n < 3:
        flags.append(f"only {n} of 3 replicates finished — "
                     f"the spread is not yet an uncertainty estimate")
    # The old flag here tested "replicate SD > 2 x mean bootstrap", i.e. the
    # null that the bootstrap is right -- a null this script's own docstring
    # rejects. Measured at n = 3: it fires on 1.8% of correct data and catches
    # a genuine 2x understatement only 36.7% of the time (64.1% at 3x). A test
    # that misses two thirds of what it looks for should not be the mechanism;
    # taking the larger error unconditionally, as above, needs no test at all.
    # What IS worth saying is when another replicate would actually help.
    if sd is not None and err is not None and sd > 2.0 * boot_mean > 0:
        want = math.ceil((sd / max(boot_mean, 1e-9)) ** 2)
        flags.append(f"replicate scatter {sd:.2f} kcal/mol against a mean "
                     f"bootstrap error of {boot_mean:.2f}: the runs disagree "
                     f"by more than their own error bars, so this edge is "
                     f"sampling-limited. The reported error already uses the "
                     f"larger of the two; a 4th replicate is the cheapest way "
                     f"to pin it (about {min(want, 9)} would match the "
                     f"bootstrap's precision)")
    if err is not None and err > 1.0:
        flags.append(f"uncertainty on the mean {err:.2f} kcal/mol is above the "
                     f"1 kcal/mol scale the challenge is scored on — that "
                     f"scale applies to the error on the prediction, which is "
                     f"this number and not the replicate scatter")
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
        # The runs of this edge that are NOT in the mean above, and why. An
        # empty dict means every finished run ran the planned protocol.
        "set_aside": {str(i): {"why": aside[i],
                               "ddG_BAR_kcal": reps_all[i].get("ddG_BAR_kcal")}
                      for i in sorted(aside)},
        "ddG_per_replicate_kcal": {str(k): reps[k]["ddG_BAR_kcal"] for k in order},
        "bootstrap_err_per_replicate_kcal": {str(k): reps[k].get("ddG_BAR_err_kcal")
                                             for k in order},
        "ddG_mean_kcal": round(mean, 3),
        # The quantity to quote this edge with, and the one the cycle-closure
        # test consumes: the larger of the replicate SEM and the bootstrap
        # error on the mean. Not the scatter below it.
        "ddG_err_kcal": round(err, 3) if err is not None else None,
        "ddG_scatter_sd_kcal": round(sd, 3) if sd is not None else None,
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
        if not agg["n_replicates"]:
            print(f"{edge} [{ff}]  no run under the current settings "
                  f"({len(agg['set_aside'])} set aside)")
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

#!/usr/bin/env python
"""
09m — The diagnostics that cost no GPU time, on work values we already have.

Baumann, Gapsys, de Groot & Mobley (J. Phys. Chem. B 2021, 125, 4241) document
how these calculations fail, and the central warning is that overlapping work
distributions are a *necessary but not sufficient* condition. An edge can show
clean overlap, a BAR Conv near zero and tight bootstrap errors while being
quietly wrong, because the end-state ensemble it sampled was not the
equilibrium one. Their diagnostics for that are computable from data every run
already produces -- no extra simulation at all:

  TREND     Work against transition index. Frames are extracted in time order
            and dhdl<i> indexes that order, so the index IS simulation time. A
            drift along it means the end state was still relaxing when the
            switches launched. More switches cannot fix it; only longer
            equilibration can. This is the one diagnostic that distinguishes
            "needs more sampling" from "needs more switches", and the project
            had no way to tell them apart.

  HALVES    Mean work over the first half of the transitions against the
            second, in units of the combined standard error. Blunter than the
            trend fit but it survives a non-linear drift, which a slope does
            not.

  TAIL      How much of the Jarzynski exponential average rests on the single
            most favourable transition. This one is reported, not policed, and
            the reason is worth stating: exp(-W/RT) with RT = 2.48 kJ/mol spans
            a factor of 55 per 10 kJ/mol of work, so for any realistic width
            the smallest value dominates by construction. Checked against
            synthetic draws: a perfectly stationary set with sigma = 10 kJ/mol
            already puts 65% of the average on one transition out of 80. That
            is not a fault in the run, it is why JARZ and CGI are not the
            primary estimator here -- BAR assumes only the Crooks relation and
            is driven by the overlap region, not by the tail. The number is
            kept because it says how far the Gaussian estimators can be
            trusted on this edge, and it is flagged only when it is so extreme
            that quoting them at all would mislead.

None of this needs a GPU. It needs the per-transition work values, which 09b
now saves as work_fwd.dat / work_rev.dat.

    .local/alchemi_env/bin/python scripts/09m_work_diagnostics.py --edge <id>
    .local/alchemi_env/bin/python scripts/09m_work_diagnostics.py --all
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

RT = 8.314462618e-3 * 298.15        # kJ/mol at the simulation temperature


def read_work(path: Path) -> list[float]:
    """Work values in transition order, from pmx's -oA/-oB output.

    The file is two columns, dhdl path and work. pmx writes them in the order
    the files were given on the command line, which is dhdl0, dhdl1, ... --
    but the index is recovered from the filename rather than trusted to the
    line order, because a reordering here would silently turn the trend test
    into noise.
    """
    rows: list[tuple[int, float]] = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            w = float(parts[-1])
        except ValueError:
            continue
        digits = "".join(ch for ch in Path(parts[0]).stem if ch.isdigit())
        if not digits:
            continue
        rows.append((int(digits), w))
    rows.sort()
    return [w for _, w in rows]


def linfit(y: list[float]) -> tuple[float, float]:
    """Least-squares slope of y against its index, and the slope's std error."""
    n = len(y)
    if n < 4:
        return 0.0, float("inf")
    xs = list(range(n))
    mx = (n - 1) / 2
    my = sum(y) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (v - my) for x, v in zip(xs, y))
    slope = sxy / sxx
    resid = [v - (my + slope * (x - mx)) for x, v in zip(xs, y)]
    s2 = sum(r * r for r in resid) / (n - 2)
    return slope, math.sqrt(s2 / sxx)


def mean_sd(y: list[float]) -> tuple[float, float]:
    n = len(y)
    m = sum(y) / n
    if n < 2:
        return m, 0.0
    return m, math.sqrt(sum((v - m) ** 2 for v in y) / (n - 1))


def diagnose_direction(w: list[float]) -> dict:
    n = len(w)
    mean, sd = mean_sd(w)
    slope, slope_err = linfit(w)
    # Total drift across the whole run, which is the quantity that matters --
    # a slope per transition is meaningless without the number of transitions.
    drift = slope * (n - 1)
    drift_err = slope_err * (n - 1)

    half = n // 2
    m1, s1 = mean_sd(w[:half])
    m2, s2 = mean_sd(w[half:])
    se = math.sqrt(s1 ** 2 / max(half, 1) + s2 ** 2 / max(n - half, 1))
    halves_sigma = abs(m2 - m1) / se if se else float("inf")

    # Jarzynski weight of the single most favourable transition. Shifted by the
    # minimum first, so the exponentials stay finite.
    wmin = min(w)
    terms = [math.exp(-(v - wmin) / RT) for v in w]
    top = max(terms) / sum(terms)

    return {
        "n": n,
        "mean_kJ": round(mean, 2),
        "std_kJ": round(sd, 2),
        "drift_kJ": round(drift, 2),
        "drift_err_kJ": round(drift_err, 2),
        "drift_sigma": round(abs(drift) / drift_err, 2) if drift_err else None,
        "drift_as_fraction_of_std": round(abs(drift) / sd, 2) if sd else None,
        "halves_diff_kJ": round(m2 - m1, 2),
        "halves_sigma": round(halves_sigma, 2),
        "jarz_top_term_weight": round(top, 3),
    }


def assess_leg(legdir: Path) -> dict | None:
    files = {"fwd": legdir / "work_fwd.dat", "rev": legdir / "work_rev.dat"}
    if not all(f.exists() for f in files.values()):
        return None
    out: dict = {}
    flags: list[str] = []
    for d, f in files.items():
        w = read_work(f)
        if len(w) < 8:
            return None
        r = diagnose_direction(w)
        out[d] = r

        # A drift is only interesting against the width of the distribution it
        # sits in: BAR integrates over that width, so a drift well inside it
        # changes nothing, while a drift comparable to it means the two halves
        # of the run sampled different ensembles.
        if (r["drift_sigma"] or 0) > 3 and (r["drift_as_fraction_of_std"] or 0) > 0.5:
            flags.append(
                f"{d}: work drifts {r['drift_kJ']:+.1f} kJ/mol across the run "
                f"({r['drift_sigma']:.1f} sigma, {r['drift_as_fraction_of_std']:.2f} "
                f"of the distribution width) — the end state was still relaxing; "
                f"lengthen equil_ns, not the switches")
        if r["halves_sigma"] > 4 and (r["drift_as_fraction_of_std"] or 0) > 0.5:
            flags.append(
                f"{d}: first and second halves differ by "
                f"{r['halves_diff_kJ']:+.1f} kJ/mol ({r['halves_sigma']:.1f} sigma) "
                f"— the equilibrium trajectory is not stationary")
        if r["jarz_top_term_weight"] > 0.9:
            flags.append(
                f"{d}: one transition of {r['n']} carries "
                f"{100 * r['jarz_top_term_weight']:.0f}% of the exponential "
                f"average — JARZ and CGI must not be quoted for this leg at "
                f"all; BAR is unaffected, being driven by the overlap region "
                f"rather than the tail")
    out["flags"] = flags
    return out


def conv_residual(leg: dict, n: int | None = None,
                  reps: int = 200, seed: int = 0) -> tuple[float, str] | None:
    """How anomalous is this leg's BAR Conv, given the shape of its own work
    distributions?

    Comparing BAR Conv to zero is wrong, and measurably so. Conv is largely a
    readout of the dissipation and of the forward/reverse width asymmetry, not
    of convergence. Measured here by drawing Crooks-consistent Gaussian work
    through pmx's own BAR class, at dG = 5 kJ/mol, n = 80:

        Wdiss  2.0 kJ/mol -> Conv = +0.001    Wdiss 30.0 -> Conv = +0.222
        Wdiss  5.0         -> Conv = +0.016   Wdiss 61.6 -> Conv = +0.990
        Wdiss 18.8         -> Conv = +0.064

    So a leg dissipating 60 kJ/mol scores ~+1.0 when it is *perfect*. Our
    charge-bridge water leg dissipates 123 kJ/mol: a null draw at that
    dissipation and n = 120 gives Conv = +0.977 +/- 0.107, against a gate
    criterion of |Conv| <= 0.5. That leg could not pass however well it was
    equilibrated, and the measured +0.63 was in fact BETTER than the ideal.

    Against a null drawn at each leg's own observed means and widths the
    picture inverts and becomes useful:

        tier-A complex: measured +0.22, null +0.243 +/- 0.194  ->  -0.1 sigma
        bridge water:   measured +0.63, null -0.488 +/- 0.262  ->  +4.3 sigma

    The tier-A leg is entirely explained by its distribution shape; the bridge
    water leg is genuinely anomalous. Same number, opposite readings, and only
    the shape-matched null tells them apart.

    Needs only what the summary already records: the two Gaussian means and
    widths, and the transition count. Returns (residual in sigma, note).
    """
    try:
        import numpy as np
        from pmx.estimators import BAR
    except Exception:                                         # pragma: no cover
        return None

    # The null is drawn from Gaussians, so it is only a null where the work
    # really is Gaussian. Checked, and it matters: on the four legs on disk
    # the residual flags exactly the two that fail KS (bridge water 1/2 at
    # +4.5 sigma, bridge complex 0/2 at +6.6 sigma) and clears exactly the two
    # that pass it (tier-A complex 2/2 at -0.1 sigma). A Gaussian null applied
    # to non-Gaussian work measures non-Gaussianity and would report it as a
    # convergence failure -- which pmx's KS test already says, more directly.
    # So: no verdict here unless both directions passed KS.
    if leg.get("ks_ok") != 2:
        return None

    conv = leg.get("BAR_convergence")
    mf, sf = leg.get("work_fwd_mean_kJ"), leg.get("work_fwd_std_kJ")
    mr, sr = leg.get("work_rev_mean_kJ"), leg.get("work_rev_std_kJ")
    n = n or leg.get("n_switches")
    if None in (conv, mf, sf, mr, sr, n) or not sf or not sr:
        return None

    rng = np.random.default_rng(seed)
    draws = [BAR(rng.normal(mf, sf, int(n)), rng.normal(mr, sr, int(n)),
                 T=298.15, nboots=0).conv for _ in range(reps)]
    mu, sd = float(np.mean(draws)), float(np.std(draws))
    if not sd:
        return None
    z = (conv - mu) / sd
    return z, (f"Conv {conv:+.2f} against a null of {mu:+.3f} +/- {sd:.3f} "
               f"drawn at this leg's own widths ({sf:.1f}/{sr:.1f} kJ/mol, "
               f"n={int(n)}) -> {z:+.1f} sigma")


def leg_drifts(res: dict | None) -> tuple[bool | None, str]:
    """Does this leg show the end-state-relaxation signature?

    Returns (verdict, one-line reason). None means we cannot tell -- no work
    values on disk -- which is not the same as "no drift" and must not be
    treated as one.

    This is the question that decides which knob to turn when BAR Conv is far
    from zero, and the two answers come from two different papers:

      drift present  -> the end state was still relaxing while the frames
                        were being taken (Baumann 2021: work versus
                        transition index is the end-state diagnostic,
                        because frames are extracted in time order).
                        Remedy: longer equilibration.

      no drift       -> the end states are stationary and the two directions
                        still fail to reconcile, so the transitions
                        themselves are too fast (Gapsys 2021, Commun. Chem.,
                        escalated a flagged charged ligand 500 ps -> 1 ns on
                        exactly this evidence). Remedy: longer switches.

    Getting this backwards wastes the budget on the knob that cannot help.
    """
    if res is None:
        return None, "no work values on disk for this leg"
    worst, why = 0.0, ""
    for d in ("fwd", "rev"):
        r = res.get(d)
        if not r:
            continue
        sig, frac = r.get("drift_sigma") or 0, r.get("drift_as_fraction_of_std") or 0
        if sig > worst:
            worst, why = sig, (f"{d}: {r['drift_kJ']:+.1f} kJ/mol across the run, "
                               f"{sig:.1f} sigma, {frac:.2f} of the width")
        if sig > 3 and frac > 0.5:
            return True, why
    return False, (why or "no direction read") + " — inside the distribution width"


def assess_run(edge: str, ff: str, rep: int) -> dict | None:
    base = RUN_ROOT / edge / ff / f"r{rep}"
    legs = {}
    for leg in ("complex", "water"):
        r = assess_leg(base / leg)
        if r is not None:
            legs[leg] = r
    if not legs:
        return None
    return {"edge_id": edge, "ff": ff, "replicate": rep, "legs": legs,
            "flags": [f"{leg}: {fl}" for leg, r in legs.items()
                      for fl in r["flags"]]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge")
    ap.add_argument("--ff", default="gaff2")
    ap.add_argument("--replicate", type=int, default=1)
    ap.add_argument("--all", action="store_true",
                    help="every run on disk that has work values")
    ap.add_argument("--write", action="store_true",
                    help="also save work_diagnostics.json next to the run")
    opts = ap.parse_args()

    jobs: list[tuple[str, str, int]] = []
    if opts.all:
        with PLAN.open() as fh:
            for row in csv.DictReader(fh):
                for ff in ("gaff2", "openff230"):
                    for rep in (1, 2, 3):
                        jobs.append((row["edge_id"], ff, rep))
    elif opts.edge:
        jobs = [(opts.edge, opts.ff, opts.replicate)]
    else:
        raise SystemExit("give --edge or --all")

    seen = 0
    for edge, ff, rep in jobs:
        res = assess_run(edge, ff, rep)
        if res is None:
            continue
        seen += 1
        print(f"\n{edge} [{ff}] r{rep}")
        for leg, r in res["legs"].items():
            for d in ("fwd", "rev"):
                x = r[d]
                print(f"  {leg:<8} {d}  n={x['n']:<4} "
                      f"W = {x['mean_kJ']:8.2f} +- {x['std_kJ']:6.2f}  "
                      f"drift {x['drift_kJ']:+7.2f} ({x['drift_sigma']} sigma, "
                      f"{x['drift_as_fraction_of_std']} of width)  "
                      f"halves {x['halves_sigma']:.1f} sigma  "
                      f"JARZ top term {100 * x['jarz_top_term_weight']:.0f}%")
        if res["flags"]:
            for fl in res["flags"]:
                print(f"    ! {fl}")
        else:
            print("    clean — no drift, stationary halves")
        if opts.write:
            out = RUN_ROOT / edge / ff / f"r{rep}" / "work_diagnostics.json"
            out.write_text(json.dumps(res, indent=2) + "\n")

    if seen == 0:
        print("no runs with work values found. 09b saves work_fwd.dat / "
              "work_rev.dat from 2026-12-23 on; runs finished before that have "
              "only their dhdl files, and can be re-analysed with pmx analyse "
              "-oA/-oB without resimulating anything.")
    else:
        print(f"\n{seen} run(s) examined")


if __name__ == "__main__":
    main()

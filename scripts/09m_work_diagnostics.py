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

# The smallest drift worth acting on, in kJ/mol. Set from what we are trying
# to protect: 0.5 kcal/mol = 2.1 kJ/mol is half the scoring scale, and a drift
# whose effect on one leg stays well inside that cannot move a ddG enough to
# matter. Expressed in kJ/mol rather than in units of the work spread, because
# a drift matters through its effect on the free energy, not through its size
# relative to how wide the work distribution happens to be.
DRIFT_FLOOR_KJ = 2.0

# Below this overlap coefficient a leg carries a warning. It is the one
# published floor for the overlap of forward and reverse work distributions:
# CHARMM's BAR implementation uses >= 1 % "as a guideline for generating free
# energy predictions", as cited by Wan, Bhati & Coveney, JCTC 19, 7846 (2023),
# their ref 47. A WARNING and never a rejection, on Wan's own conclusion: "the
# absence of overlap does not lead to an abrupt increase in the inaccuracy of
# predicted binding free energy differences. Therefore, we would recommend
# that a warning message be issued instead of rejecting the free energy
# estimate when the overlap is low or absent." Until 2026-12-24 the draft
# policy rejected below 0.10, a number with no source, ten times stricter
# than the published one, and applied as the thing its own citation advises
# against. notes/05_decisions_and_automation.md P2 is the authority; this
# constant must agree with it.
OVERLAP_WARN = 0.01


def pmx_missing() -> str | None:
    """Why pmx's BAR cannot be used here, or None if it can.

    Every estimator in this module needs pmx, and each returns None when the
    import fails -- the same None it returns when the work values are not on
    disk. A caller that reads that None as "no data" reports the wrong cause,
    and on 2026-12-23 the gate did exactly that: it told us to re-run the
    bridge's 200 ps leg with --keep-raw when both work files were already
    there, 120 values each, and the only thing wrong was that the gate had
    been started with the system python instead of ALCHEMI_ENV's. Two hours of
    GPU time for a missing PYTHONPATH. Ask this before blaming the data.
    """
    try:
        from pmx.estimators import BAR                        # noqa: F401
    except Exception as exc:
        return f"pmx is not importable here ({exc}); run under ALCHEMI_ENV"
    return None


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
        # The smallest total drift this leg could have resolved at 2 sigma.
        # Reported because a "no drift" verdict is meaningless without it: on
        # a leg with sigma_W = 12 kJ/mol and n = 80 the floor is ~9 kJ/mol, so
        # silence there does not mean stationary, it means unable to tell.
        "drift_floor_kJ": round(2 * drift_err, 2),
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
        # Two clauses on genuinely different axes: is the drift resolved, and
        # is it big enough to matter. The previous pair -- 3 sigma AND more
        # than half the distribution width -- measured the same thing twice.
        # Calibrated on pure noise, the 3-sigma clause needs 1.15 sigma_W at
        # n = 80 and 0.94 at n = 120, so it always bound first and the width
        # clause never fired alone. On the tier-A complex leg that put the
        # detection floor at 3.4 kcal/mol of drift, which nothing short of a
        # catastrophe reaches.
        if (r["drift_sigma"] or 0) > 2 and abs(r["drift_kJ"]) > DRIFT_FLOOR_KJ:
            flags.append(
                f"{d}: work drifts {r['drift_kJ']:+.1f} kJ/mol across the run "
                f"({r['drift_sigma']:.1f} sigma, floor {r['drift_floor_kJ']:.1f} "
                f"kJ/mol) — the end state was still relaxing; lengthen "
                f"equil_ns, not the switches")
        # OR-ed with the drift test, not AND-ed with a slope-derived number.
        # The point of a halves test is to survive a non-monotonic drift, and
        # gating it on drift_as_fraction_of_std -- a slope quantity -- silenced
        # exactly the basin-hopping it exists to catch.
        if r["halves_sigma"] > 2.5 and abs(r["halves_diff_kJ"]) > DRIFT_FLOOR_KJ:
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
    # Overlap, from the same work values, with dG taken as the midpoint of
    # the two means -- which is BAR's answer for equal widths and close
    # enough for a crossing count.
    try:
        wfl, wrl = read_work(files["fwd"]), read_work(files["rev"])
        dg_mid = (sum(wfl) / len(wfl) + sum(wrl) / len(wrl)) / 2
        ov = overlap(wfl, wrl, dg_mid)
        out["overlap"] = ov
        cross = min(ov["fwd_below_dG"], ov["rev_above_dG"])

        def _fmt(v):
            return "n/a" if v is None else f"{v:.3f}"

        three = (f"overlap {ov['coefficient']:.3f} hist / "
                 f"{_fmt(ov.get('coefficient_kde'))} kde / "
                 f"{_fmt(ov.get('coefficient_gauss'))} gauss")
        if cross < 2:
            flags.append(
                f"only {ov['fwd_below_dG']}/{ov['n_fwd']} forward and "
                f"{ov['rev_above_dG']}/{ov['n_rev']} reverse transitions cross "
                f"dG ({three}, hysteresis "
                f"{ov['hysteresis_kJ']:.0f} kJ/mol, {_widths(ov)}) — BAR's "
                f"error bar stays "
                f"honest this far out but grows fast; below this it becomes "
                f"uninformative rather than wrong. A WARNING, not a rejection "
                f"(Wan 2023). Lengthening the switch is not the remedy: their "
                f"8x lengthening left the overlap unchanged")
        # The overlap warning proper, on the best of the three estimates so
        # that a leg is not flagged for the histogram's bin-edge artefact
        # alone. 0.01 is the one published floor: CHARMM's BAR, as cited by
        # Wan et al. (their ref 47). It is a warning because Wan's own
        # conclusion is that "the absence of overlap does not lead to an
        # abrupt increase in the inaccuracy" and that a warning should be
        # issued "instead of rejecting the free energy estimate".
        best = max(v for v in (ov["coefficient"], ov.get("coefficient_kde"),
                               ov.get("coefficient_gauss")) if v is not None)
        ov["coefficient_best"] = round(best, 4)
        ov["low_overlap_warning"] = bool(best < OVERLAP_WARN)
        if best < OVERLAP_WARN:
            flags.append(
                f"LOW OVERLAP WARNING: {three}; the largest is below "
                f"{OVERLAP_WARN} — report this leg, do not drop it "
                f"({_widths(ov)})")
    except Exception:                                         # pragma: no cover
        pass

    scan = discard_scan(legdir)
    if scan:
        out["discard_scan"] = scan
        if scan["max_shift_sigma"] > 2 and scan["max_shift_kJ"] > DRIFT_FLOOR_KJ:
            flags.append(
                f"dG moves {scan['max_shift_kJ']:.2f} kJ/mol "
                f"({scan['max_shift_sigma']:.1f} sigma) when the leading "
                f"transitions are dropped — the early frames came from a "
                f"different ensemble; lengthen equil_ns")
    out["flags"] = flags
    return out


def _widths(ov: dict) -> str:
    """The two work spreads and their ratio, for a flag that is already firing.

    REPORTED, NEVER POLICED, and there is no threshold on it anywhere in this
    file. The ratio does not say a leg is bad: measured over all 34 legs of
    the 17 on-plan runs finished by 2026-12-24, the widest ratio belongs to
    a leg nobody worries about --

        leg                            ratio  overlap(kde)
        A_015__A_020 r1 complex         1.95         0.037
        A_052__A_052_q2 r1 complex      1.94         0.040
        A_010__A_038 r1 complex         1.87         0.169   <- healthy
        A_014__A_019 r1 complex         1.46         0.003
        A_001__A_017 r1 complex         ~1.0         0.014
        (median over all 34 legs: 1.12)

    -- so a ratio alone would flag A_010__A_038, which has a well-sampled
    crossing region and needs nothing. It earns its place only where the
    overlap is ALREADY thin, which is why it is printed inside those two
    flags and nowhere else.

    What it adds there: when few transitions cross dG, BAR is placing dG by
    extrapolating the two tails rather than by reading sampled data, and
    extrapolation is only as good as the shape assumed. The synthetic draws
    tabulated in overlap() -- the ones showing BAR's stated error stays
    honest down to an overlap of 0.003 -- are Crooks-consistent Gaussians of
    EQUAL width. Two tidy bells of the same spread, far apart, are the case
    that table covers. One direction twice as wide as the other is not, and
    the sign of the error there has not been measured here. So the ratio
    separates two legs that the overlap number alone reports identically:
    A_001__A_017 (ratio ~1.0, both directions ~7.7 kJ/mol wide) sits inside
    the tabulated case; A_015__A_020 (9.3 against 18.1) sits outside it.

    This is a note to the reader, not a verdict. Replicate spread is the only
    thing that settles whether such a leg is actually wrong.
    """
    wr_ = ov.get("width_ratio")
    if wr_ is None:
        return "widths unavailable"
    return (f"widths {ov['sd_fwd_kJ']:.1f} fwd / {ov['sd_rev_kJ']:.1f} rev "
            f"kJ/mol, ratio {wr_:.2f}")


def overlap(wf: list[float], wr: list[float], dg: float) -> dict:
    """How much do the two work distributions actually meet?

    BAR needs the region where both directions have samples; everything else
    is extrapolation. Nothing in this repo measured it until 2026-12-23, and
    the first measurement was alarming: on the charge bridge's complex leg,
    1 of 120 forward transitions falls below dG and 2 of 120 reverse fall
    above it, for an empirical overlap coefficient of 0.025.

    Then measured properly, because the alarm needed checking. Crooks-
    consistent Gaussian draws at n = 120, comparing BAR's RMS error against
    the error BAR itself reports:

        Wdiss  overlap  crossings  true RMS  stated  ratio
            2    0.465       31.4      0.23    0.21   1.11
           10    0.135        9.2      0.52    0.58   0.89
           20    0.034        3.0      1.18    1.19   0.99
           35    0.003        0.4      2.72    3.08   0.88
           51    0.000        0.1      4.43   15.77   0.28

    So low overlap does NOT give BAR a hidden bias behind a falsely small
    error bar. At our leg's overlap the reported error is honest to within
    1%, and past that the error balloons rather than lying -- it becomes
    uninformative, which is a safe failure. The practical floor is where the
    stated error stops being useful, not where it stops being true.

    The caveat that remains, and it is not small: those draws are Gaussian,
    and our leg's work is not (KS p = 0.03 and 0.00). For heavy-tailed work
    the missing tail is exactly what BAR cannot see, and this table does not
    cover it. Only replicate spread would settle that, and the gate runs at
    n = 1.

    THREE ESTIMATES, not one, added 2026-12-24. The definition -- the area
    where the two densities overlap -- is Wan, Bhati & Coveney's exactly
    (JCTC 19, 7846 (2023): "we define an overlap coefficient as the area of
    intersection of the two probability density functions", of "the forward
    and reverse work values from the complex simulations"). So the number is
    comparable to theirs in DEFINITION. It is not obviously comparable in
    ESTIMATE, and the gap matters at the low end where we decide things:

        leg                          20 bins   60 bins  120 bins  Gaussian
        A_002__A_020 r1 water          0.525     0.487     0.363     0.506
        A_002__A_020 r1 complex        0.150     0.125     0.100     0.182
        A_020__A_050 r6 complex        0.112     0.075     0.050     0.147
        A_002__A_050 r1 complex        0.012     0.000     0.000     0.016

    A histogram overlap is biased DOWNWARDS, and the bias grows with the bin
    count: fine bins leave cells where only one direction happens to have a
    sample, and every such cell contributes zero. At 60 bins and n = 80 the
    fixed grid turns an overlap of ~0.016 into a reported 0.000. The "zero
    overlap" legs in this project are mostly sparse, not disjoint.

    Wan et al. give no estimator at all -- their full text contains no
    "histogram", no "bins", no "kernel", no "density estimate". Their 0.5
    boundary therefore cannot be compared against one bin count and called
    settled. So report all three and let the reader see the spread:

      coefficient       the 60-bin histogram, kept unchanged so that every
                        number written down before 2026-12-24 still means
                        what it said.
      coefficient_kde   Gaussian KDE, Scott bandwidth, integrated on a fine
                        grid. Nonparametric and free of bin edges, which is
                        the specific artefact above; it still smooths, so it
                        reads high when a distribution is genuinely ragged.
      coefficient_gauss two normals fitted to the two samples, overlapped
                        analytically. No binning and no smoothing choice,
                        but it assumes Gaussianity -- which our worst legs
                        fail (KS p = 0.03 and 0.00). The sign of its error
                        there has not been measured: a heavy tail both
                        reaches further towards the other distribution and
                        inflates the fitted width, and those pull opposite
                        ways.

    None of the three is the truth. Taken together they bracket it, and when
    they disagree by more than about a factor of two the leg is too sparse
    for any of them to carry a decision on its own.

    Also returned, and not part of the coefficient: sd_fwd_kJ, sd_rev_kJ and
    their width_ratio. Reported only; _widths() above says what they are for
    and why nothing thresholds on them.

    Units do not enter. The coefficient is dimensionless and invariant under
    a linear rescaling of the work axis, measured: recomputing these legs in
    kcal/mol instead of kJ/mol moves the 60-bin value by at most 0.001.
    """
    import numpy as np
    f, r = np.asarray(wf, float), np.asarray(wr, float)
    lo, hi = min(f.min(), r.min()), max(f.max(), r.max())
    bins = np.linspace(lo, hi, 60)
    hf, _ = np.histogram(f, bins=bins, density=True)
    hr, _ = np.histogram(r, bins=bins, density=True)
    coeff = float(np.minimum(hf, hr).sum() * (bins[1] - bins[0]))
    n_f, n_r = int((f < dg).sum()), int((r > dg).sum())
    sd_f, sd_r = float(f.std(ddof=1)), float(r.std(ddof=1))
    out = {"coefficient": round(coeff, 4),
           "fwd_below_dG": n_f, "rev_above_dG": n_r,
           "n_fwd": len(f), "n_rev": len(r),
           "hysteresis_kJ": round(float(f.mean() - r.mean()), 2),
           "sd_fwd_kJ": round(sd_f, 2), "sd_rev_kJ": round(sd_r, 2),
           "width_ratio": (round(max(sd_f, sd_r) / min(sd_f, sd_r), 2)
                           if min(sd_f, sd_r) > 0 else None)}
    out.update(_overlap_binning_free(f, r))
    return out


def _overlap_binning_free(f, r) -> dict:
    """The two estimates of the same area that do not use bin edges.

    Separated from overlap() so that a missing scipy degrades to the
    histogram alone rather than losing the whole diagnostic: 09m runs on
    hosts this repo does not control.
    """
    import numpy as np
    sf, sr = float(f.std(ddof=1)), float(r.std(ddof=1))
    if not (sf > 0 and sr > 0) or len(f) < 3 or len(r) < 3:
        return {"coefficient_kde": None, "coefficient_gauss": None}
    mf, mr = float(f.mean()), float(r.mean())
    # A grid wide enough that both densities have decayed at both ends, and
    # fine enough that the trapezoid rule is not itself the error.
    lo = min(mf - 6 * sf, mr - 6 * sr)
    hi = max(mf + 6 * sf, mr + 6 * sr)
    x = np.linspace(lo, hi, 20001)
    # numpy 2 renamed trapz to trapezoid and later removed the old name; the
    # cluster and the desktop are not guaranteed to be on the same side of it.
    trapz = getattr(np, "trapezoid", None) or np.trapz
    try:
        from scipy.stats import gaussian_kde, norm
    except Exception:                                         # pragma: no cover
        return {"coefficient_kde": None, "coefficient_gauss": None}
    try:
        kde = float(trapz(np.minimum(gaussian_kde(f)(x),
                                     gaussian_kde(r)(x)), x))
    except Exception:                                         # pragma: no cover
        kde = None
    gauss = float(trapz(np.minimum(norm.pdf(x, mf, sf),
                                   norm.pdf(x, mr, sr)), x))
    return {"coefficient_kde": None if kde is None else round(kde, 4),
            "coefficient_gauss": round(gauss, 4)}


def discard_scan(legdir: Path, ks: tuple[int, ...] = (0, 10, 20, 40)
                 ) -> dict | None:
    """Recompute dG after dropping the leading k transitions of each direction.

    This is Baumann et al.'s actual end-state test, and it is stronger than any
    slope through the work values for a simple reason: dG is estimated far more
    precisely than a trend. On a leg with sigma_W = 12 kJ/mol and n = 80 the
    slope can only resolve a drift of ~9 kJ/mol at 2 sigma -- 2.3 kcal/mol --
    while BAR pins dG on the same data to about 1.3 kJ/mol.

    Frames are extracted in time order, so dropping the leading k is dropping
    the earliest equilibration time. If dG moves as k grows, those early frames
    came from a different ensemble and the end state had not settled. If dG
    sits still, the equilibration was long enough, whatever the slope says.

    Baumann's own finding is why this is worth the arithmetic: as few as 17 of
    160 transitions started from the wrong rotamer were enough to stop a leg
    converging to the right answer, "since the tails of the distribution have a
    large statistical weight". A handful of bad early frames is exactly what a
    slope averages away and a discard scan exposes.
    """
    try:
        from pmx.estimators import BAR
    except Exception:                                         # pragma: no cover
        return None
    wf = read_work(legdir / "work_fwd.dat")
    wr = read_work(legdir / "work_rev.dat")
    if len(wf) < 40 or len(wr) < 40:
        return None
    out, base = {}, None
    for k in ks:
        if len(wf) - k < 20 or len(wr) - k < 20:
            continue
        b = BAR(wf[k:], wr[k:], T=298.15, nboots=0)
        out[f"drop{k}"] = {"n": len(wf) - k, "dG_kJ": round(b.dg, 3),
                           "err_kJ": round(b.err_boot if hasattr(b, "err_boot")
                                           else b.err, 3)}
        if k == 0:
            base = b.dg
    if base is None or len(out) < 2:
        return None
    moves = [v["dG_kJ"] - base for v in out.values()]
    err0 = out["drop0"]["err_kJ"] or 1e-9
    out["max_shift_kJ"] = round(max(abs(m) for m in moves), 3)
    out["max_shift_sigma"] = round(out["max_shift_kJ"] / err0, 2)
    return out


def subset_bar(legdir: Path, every: int) -> dict | None:
    """BAR on every `every`-th work value of a finished leg.

    Lets a long-switch run be compared against a short-switch one at matched
    total cost without spending any GPU time: 30 of 120 switches at 200 ps is
    6 ns, the same as 120 at 50 ps, and the work values are already on disk.
    Taking every fourth rather than the first thirty keeps the subset spread
    over the whole equilibration instead of concentrated in its first quarter.
    """
    try:
        from pmx.estimators import BAR
    except Exception:                                         # pragma: no cover
        return None
    wf = read_work(legdir / "work_fwd.dat")[::max(1, every)]
    wr = read_work(legdir / "work_rev.dat")[::max(1, every)]
    if len(wf) < 8 or len(wr) < 8:
        return None
    # pmx prints 400 progress lines per bootstrap; the gate's log should not
    # carry them.
    import contextlib, io
    import numpy as np
    buf = io.StringIO()
    # pmx bootstraps with the global numpy RNG and takes no seed, so an
    # unseeded call makes this subset's error bar -- and with it the gate's
    # Q1 wording -- different on every run of the same gate over the same
    # files. Measured on the bridge: 1.46 then 1.71 kJ/mol, which is the
    # difference between "200 ps is more precise by 1.2x" and "no better".
    # A verdict that moves when nothing moved is not a verdict. 2000 draws
    # rather than 200 because 30 work values cost nothing to resample.
    np.random.seed(20261223)
    with contextlib.redirect_stdout(buf):
        b = BAR(wf, wr, T=298.15, nboots=2000)
    return {"n": len(wf), "every": every, "dG_kJ": round(b.dg, 3),
            "err_kJ": round(float(b.err_boot), 3)}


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

    # Prefer the discard scan when the raw work values are still there: it
    # asks the question of dG directly and resolves far more than a slope.
    scan = res.get("discard_scan")
    if scan:
        shift, sig = scan.get("max_shift_kJ"), scan.get("max_shift_sigma")
        if shift is not None and sig is not None:
            note = (f"dropping the leading transitions moves dG by "
                    f"{shift:.2f} kJ/mol ({sig:.1f} sigma)")
            if sig > 2 and shift > DRIFT_FLOOR_KJ:
                return True, note
            if shift <= DRIFT_FLOOR_KJ:
                return False, note + " — the early frames change nothing"
            return None, note + (" — resolved but below the floor, or large but "
                                 "unresolved; cannot choose a knob on this")

    # Fall back to the slope, with its detection floor stated. A floor above
    # the drift that would matter means silence is uninformative, not clean --
    # the difference between "no drift" and "cannot tell", which the first
    # version of this function collapsed into "no drift" and then used to
    # send the remedy to the switch length.
    worst, why, floor = 0.0, "", 0.0
    for d in ("fwd", "rev"):
        r = res.get(d)
        if not r:
            continue
        sig = r.get("drift_sigma") or 0
        fl = r.get("drift_floor_kJ") or 0
        floor = max(floor, fl)
        if sig > worst:
            worst, why = sig, (f"{d}: {r['drift_kJ']:+.1f} kJ/mol across the run, "
                               f"{sig:.1f} sigma, floor {fl:.1f} kJ/mol")
        if sig > 2 and abs(r.get("drift_kJ") or 0) > DRIFT_FLOOR_KJ:
            return True, why
    if not why:
        return None, "no direction read"
    if floor > DRIFT_FLOOR_KJ:
        return None, (why + f" — no drift resolved, but this leg could hide up "
                            f"to {floor:.1f} kJ/mol, above the {DRIFT_FLOOR_KJ} "
                            f"kJ/mol that would matter. Not evidence of a "
                            f"stationary end state")
    return False, why + " — stationary to within what matters"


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
        # Enumerate the replicates that are ON DISK, not the three the plan
        # asks for. This used to be `for rep in (1, 2, 3)`, which silently
        # dropped every repeat run above r3 -- and a campaign-wide drift audit
        # that skips the repeats is the one case it exists for, since a drift
        # seen twice on independent seeds is a finding and a drift seen once is
        # a candidate. The plan still supplies the edge order, so an edge with
        # no runs yet is still reported as absent rather than vanishing.
        planned = [row["edge_id"] for row in csv.DictReader(PLAN.open())]
        order = {e: i for i, e in enumerate(planned)}
        found: list[tuple[str, str, int]] = []
        for d in RUN_ROOT.glob("*/*/r*"):
            if not d.is_dir():
                continue
            rep = "".join(ch for ch in d.name if ch.isdigit())
            if not rep or d.parents[1].name not in order:
                continue
            found.append((d.parents[1].name, d.parent.name, int(rep)))
        jobs = sorted(set(found),
                      key=lambda j: (order[j[0]], j[1], j[2]))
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

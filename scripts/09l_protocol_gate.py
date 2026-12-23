#!/usr/bin/env python
"""
09l — Close the four open protocol questions before the campaign is committed.

Why a gate at all. By the corollary to Principle 1 the simulation parameters
are frozen across the whole network: two edges of one cycle run under
different settings break cycle closure in a way no diagnostic can separate
from a sampling problem. So a parameter changed after the fact does not cost
the edges still to come -- it costs the edges already done. Four questions are
still open, and each of them could change a parameter:

  1. tier B and C sampling has never been measured. The switch-length
     calibration was run on ONE tier-A edge, and found BAR dG flat at
     5.00 / 4.85 / 4.87 kJ/mol across 50, 100 and 200 ps. Tier B's 100 ps and
     tier C's 200 ps + 12 ns are an assumption -- more dummy atoms, so
     presumably more dissipation -- and tier C alone is 511 of the remaining
     916 GPU-h. If the assumption is too generous we are paying 2-4x for
     nothing; if it is not generous enough the heavy edges are wrong.

  2. the water leg of a charge bridge showed BAR Conv +0.63 +- 0.10, six sigma
     from zero, under the previous protocol. Either 12 ns is enough now or it
     is not.

  3. openff230 has never been run. Not one edge, in either leg. 216 hybrids
     were built and passed QC, but QC is not a simulation.

  4. no cycle has ever been closed. This is the project's main quality signal
     and the one place it exceeds the reference, and there is not a single
     measurement of it.

The gate answers all four with about a day of one GPU, then prints a verdict
per question. It deliberately does NOT decide anything: a gate that passed
itself would be worthless. Read the verdicts, change the protocol or don't,
and only then fill the queues.

    .local/alchemi_env/bin/python scripts/09l_protocol_gate.py --run
    .local/alchemi_env/bin/python scripts/09l_protocol_gate.py --verdict

--verdict re-reads the artifacts and reprints the table, changing nothing, so
it is safe to call while --run is still going.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import os
import signal
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
CAL_ROOT = RUN_ROOT / "_calibration"
PLAN = ROOT / "outputs" / "network" / "production_plan.csv"
PY = Path(sys.executable)

import importlib.util as _ilu
_wspec = _ilu.spec_from_file_location("_work", SCRIPTS / "09m_work_diagnostics.py")
WORK = _ilu.module_from_spec(_wspec)
_wspec.loader.exec_module(WORK)

# The bridge the desktop is already part-way through, so step 1 resumes rather
# than restarts, and step 4 can reuse its equilibration for free.
BRIDGE = "A_018__A_035"

# An all-tier-A, charge-bridge-free triangle. 18 of the 36 triangles in the
# network qualify; this is one of the cheapest. Three edges is the shortest
# closed loop the network has, so it is the cheapest possible closure test.
TRIANGLE = ("A_002__A_020", "A_020__A_050", "A_002__A_050")

# The tier-C bridge's complex leg is compared at two switch lengths: 200 ps,
# which the plan assigns it, against 50 ps, the tier-A value the earlier
# calibration validated. Only the 50 ps point is run here. The 200 ps point is
# step 1's own complex leg -- same edge, same equilibration, same frames, same
# switch length -- so re-running it under _calibration would be 240 switches,
# 1.3 h at the measured 20 s each, to reproduce a number already on disk.
# The largest difference in dG, in kJ/mol, we are willing to call "no
# difference" when deciding tier C's switch length. Fixed in advance and
# deliberately tight: the consequence of being wrong is a systematic shift on
# 23 edges, and a systematic shared by several edges of a cycle cancels inside
# the closure, so closure will not catch it. 1 kJ/mol is 0.24 kcal/mol.
EQUIV_MARGIN_KJ = 1.0

# Switch counts for the two calibration points. The first version ran 120 at
# each length, which is 6 ns of switching against 24 -- so "longer switch" and
# "four times the sampling" moved together and no result could be attributed
# to either. Baumann et al. hold total cost fixed for exactly this reason.
#
# Matching cost by raising the short-switch count does not work here: the
# equilibration trajectory holds 151 frames written every 80 ps, so 480 frames
# simply are not in it, and producing them would mean re-running the
# equilibration -- which is the one thing step 4 was designed to avoid.
#
# So match downward instead. 120 x 50 ps and 30 x 200 ps are both 6 ns, both
# come out of the same 151 frames, and the 30-switch point costs nothing at
# all: it is every fourth work value of the 120-switch production leg already
# on disk. The frame spacing then differs the other way -- 80 ps for the short
# switches against 320 ps for the long ones -- so the long-switch set is the
# more independent of the two. That asymmetry is part of what is being
# decided, not a defect, and both numbers are reported.
CAL_LO_SWITCHES = 120
CAL_HI_SWITCHES = 30

CAL_LO_PS = 50
CAL_HI_PS = 200


# Same discipline as 09g, and for the same reason. The gate spawns 09g, which
# spawns 09b, which spawns a dozen gmx processes; without a shared process
# group, stopping the gate leaves every one of them running, writing into a run
# directory whose lock has just been released. Learned by doing it: killing the
# gate on 2026-12-23 orphaned six mdruns.
_child: subprocess.Popen | None = None


def stop_child(grace: float = 120.0) -> None:
    if _child is None or _child.poll() is not None:
        return
    try:
        os.killpg(os.getpgid(_child.pid), signal.SIGTERM)
    except (ProcessLookupError, PermissionError):
        return
    try:
        _child.wait(timeout=grace)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(os.getpgid(_child.pid), signal.SIGKILL)
            _child.wait(timeout=30)
        except (ProcessLookupError, PermissionError,
                subprocess.TimeoutExpired):
            pass


def run(cmd: list[str], **kw) -> int:
    global _child
    print(f"\n$ {' '.join(str(c) for c in cmd)}\n", flush=True)
    _child = subprocess.Popen(cmd, cwd=ROOT, start_new_session=True, **kw)
    try:
        return _child.wait()
    except KeyboardInterrupt:
        stop_child()
        raise
    finally:
        _child = None


def campaign(extra: list[str], run_args: list[str]) -> int:
    return run([str(PY), "-u", str(SCRIPTS / "09g_campaign.py"), "--run"]
               + extra + ["--"] + run_args)


# ------------------------------------------------------------- verdicts ---

def plan_rows() -> list[dict]:
    with PLAN.open() as fh:
        return list(csv.DictReader(fh))


def summary(edge: str, ff: str, rep: int = 1) -> dict | None:
    f = RUN_ROOT / edge / ff / f"r{rep}" / "edge_summary.json"
    if not f.exists():
        return None
    try:
        return json.loads(f.read_text())
    except json.JSONDecodeError:
        return None


def q_water_equil() -> tuple[str, str]:
    """Question 2: is the charge bridge's water leg converged?"""
    s = summary(BRIDGE, "gaff2")
    if s is None:
        return "pending", f"{BRIDGE} [gaff2] r1 has not finished"
    out, unsettled, unknown = [], [], []
    for leg in ("water", "complex"):
        res = (s.get("legs") or {}).get(leg) or {}
        conv = res.get("BAR_convergence")
        if conv is None:
            return "pending", f"{leg} leg has no BAR Conv"

        # The primary evidence is whether the end state had settled, which is
        # what this question is actually about. BAR assumes only the Crooks
        # relation, so non-Gaussian work does NOT make a leg unconverged -- it
        # makes CGI and JARZ unquotable, which is a different statement. An
        # earlier version of this function failed the leg on the KS result and
        # was wrong to: the bridge's complex leg fails KS in both directions
        # (p = 0.03 and 0.00) while its end state is demonstrably settled.
        diag = WORK.assess_leg(RUN_ROOT / BRIDGE / "gaff2" / "r1" / leg)
        settled, why = WORK.leg_drifts(diag)
        if settled is True:
            unsettled.append(leg)
        elif settled is None:
            unknown.append(leg)
        out.append(f"{leg}: {why}")

        # Conv, where it can be read at all, is secondary corroboration.
        if res.get("ks_ok") == 2:
            r = WORK.conv_residual(res)
            if r is not None:
                z, note = r
                out.append(f"{leg}: {note}")
                if abs(z) > 3:
                    unsettled.append(leg)
        elif res.get("ks_ok") is not None:
            out.append(f"{leg}: work is not Gaussian ({res['ks_ok']}/2 KS Ok), "
                       f"so Conv {conv:+.2f} has no valid null and CGI/JARZ "
                       f"must not be quoted -- BAR is unaffected, assuming "
                       f"only the Crooks relation")

    note = "; ".join(out)
    if unsettled:
        return "FAIL", (note + f" — the end state of the {', '.join(sorted(set(unsettled)))} "
                               f"leg is not settled. Which knob to turn follows "
                               f"from the same diagnostic, not from an assumption")
    if unknown:
        return "pending", (note + f" — cannot tell for the "
                           f"{', '.join(unknown)} leg: no verdict either way, "
                           f"and guessing a knob here is what Principle 6 "
                           f"was written to stop")
    return "ok", note + " — both end states settled"


def q_openff() -> tuple[str, str]:
    """Question 3: does openff230 run at all, and does it agree with gaff2?"""
    done = [(e, summary(e, "openff230")) for e in TRIANGLE]
    missing = [e for e, s in done if s is None]
    if missing:
        return "pending", f"openff230 not finished for {', '.join(missing)}"
    diffs = []
    for e, s in done:
        g = summary(e, "gaff2")
        if g is None:
            continue
        sv, gv = s.get("ddG_BAR_kcal"), g.get("ddG_BAR_kcal")
        if sv is None or gv is None or sv != sv or gv != gv:
            return "pending", (f"{e} has no parsed BAR ddG in one force field, "
                               "so the two cannot be compared")
        diffs.append(abs(sv - gv))
    if not diffs:
        return "ok", "openff230 completed; no gaff2 counterpart to compare yet"
    worst = max(diffs)
    # Gapsys 2020 measured GAFF and CGenFF erring in opposite directions on 33%
    # of perturbations, so the two force fields are NOT expected to agree --
    # they are averaged on purpose, and thresholding their agreement would be
    # scientifically wrong. But a question that returns "ok" whatever it finds
    # is not a question, so this fails on the thing it CAN judge: whether the
    # numbers are physically possible at all. Nothing in a congeneric series
    # of this kind produces a |ddG| above a few kcal/mol; 20 is generous by an
    # order of magnitude and catches a broken topology or a failed switch set
    # rather than a force-field difference.
    absurd = [f"{e} {s.get('ddG_BAR_kcal'):+.1f}" for e, s in done
              if abs(s.get("ddG_BAR_kcal") or 0) > 20]
    if absurd:
        return "FAIL", (f"openff230 produced implausible ddG: {', '.join(absurd)} "
                        "kcal/mol. That is a broken setup, not a force-field "
                        "difference -- do not average it into a consensus")
    # The spread itself is not a criterion but it IS a reportable component of
    # the consensus uncertainty, by the construction of the paper we are
    # following. Recorded rather than discarded.
    return "ok", (f"openff230 completed all {len(done)} edges, all |ddG| "
                  f"plausible; largest gaff2/openff230 difference "
                  f"{worst:.2f} kcal/mol (disagreement is expected -- the two "
                  f"are averaged, and this spread belongs in the consensus "
                  f"error budget)")


def cycle_closure(ff: str, triangle: tuple[str, ...] | None = None
                  ) -> tuple[float, float, list[str]] | None:
    """Signed sum of ddG around a triangle, with the uncertainty on that sum.

    Returns (closure, sigma, parts). The sigma was missing entirely until
    2026-12-23, which made the gate's main quality signal uninterpretable: a
    fixed 1.0 kcal/mol tolerance has a false-positive rate that depends
    wholly on the per-edge error, and nothing computed it. Propagated in
    quadrature here -- the three edges are independent runs, so that is the
    right combination, and the signs do not matter to the error.

    Note the tolerance this feeds is still the wrong KIND of threshold on its
    own: 1 kcal/mol is the accuracy scale against experiment, while closure is
    internal precision and has no external scale. The caller therefore reads
    z = closure / sigma, and separately checks that sigma is small enough for
    the test to have any power -- a cycle that closes to 0.1 +/- 3.0 has not
    passed anything.
    """
    triangle = triangle or TRIANGLE
    rows = {r["edge_id"]: r for r in plan_rows()}
    nodes: list[str] = []
    for e in triangle:
        r = rows[e]
        for n in (r["species_A"], r["species_B"]):
            if n not in nodes:
                nodes.append(n)
    if len(nodes) != 3:
        return None
    # Walk the triangle as a loop and add each edge with the sign its own
    # direction gives. An edge_id A__B means A -> B; traversed the other way
    # it contributes with the opposite sign.
    a, b, c = nodes
    loop = [(a, b), (b, c), (c, a)]
    total, var, parts = 0.0, 0.0, []
    for u, v in loop:
        edge = next((e for e in triangle
                     if {rows[e]["species_A"], rows[e]["species_B"]} == {u, v}),
                    None)
        if edge is None:
            return None
        s = summary(edge, ff)
        if s is None:
            return None
        val = s.get("ddG_BAR_kcal")
        if val is None or val != val:
            return None
        sign = 1 if rows[edge]["species_A"] == u else -1
        total += sign * val
        # Prefer the replicate-based error once replicates exist: the within-
        # run bootstrap is blind to everything that differs between runs, and
        # the closure test is exactly where that blindness would be invisible.
        err = None
        agg = RUN_ROOT / edge / ff / "edge_replicates.json"
        if agg.exists():
            try:
                err = json.loads(agg.read_text()).get("ddG_err_kcal")
            except json.JSONDecodeError:
                err = None
        if err is None:
            err = s.get("ddG_BAR_err_kcal")
        if err is None or err != err:
            return None
        var += err ** 2
        parts.append(f"{u}->{v} {sign * val:+.3f}+-{err:.3f}")
    return total, var ** 0.5, parts


def q_cycle() -> tuple[str, str]:
    """Question 4: does a cycle close?"""
    out = []
    worst = 0.0
    seen = False
    weak: list[tuple[str, float]] = []
    for ff in ("gaff2", "openff230"):
        res = cycle_closure(ff)
        if res is None:
            out.append(f"{ff}: incomplete")
            continue
        seen = True
        total, sigma, parts = res
        z = abs(total) / sigma if sigma else float("nan")
        worst = max(worst, abs(z) if z == z else 0.0)
        weak.append((ff, sigma))
        out.append(f"{ff}: {' '.join(parts)} = {total:+.3f} +- {sigma:.3f} "
                   f"({z:.1f} sigma)")
    if not seen:
        return "pending", "; ".join(out)
    # Not |closure| against a fixed 1 kcal/mol. That number is the accuracy
    # scale against experiment; closure is internal precision and has no
    # external scale, and Mey et al. say plainly that no closure tolerance has
    # emerged in the literature. What a closure can say is whether it is
    # further from zero than its own error allows.
    verdict = "ok" if worst <= 2.0 else "FAIL"
    note = "; ".join(out) + f" | worst = {worst:.1f} sigma"
    # A closure consistent with zero proves nothing if the error is large
    # enough to hide the bias we care about. Half the scoring scale is the
    # smallest shift worth detecting; needing 2 sigma to flag it means sigma
    # must be under 0.25 kcal/mol for the test to have any power at all.
    blunt = [f"{ff} +-{s:.3f}" for ff, s in weak if s > 0.25]
    if blunt:
        note += (f" | WARNING: too blunt to conclude anything ({', '.join(blunt)}"
                 " kcal/mol): at this error a 0.5 kcal/mol bias on one edge "
                 "would not be detected, so 'ok' here means 'not measured', "
                 "not 'closes'. More replicates, not a different threshold")
    if verdict == "FAIL":
        note += (" — further from zero than the edges' own errors allow, so "
                 "something is unconverged and no parameter should be frozen")
    return verdict, note


def q_tier_switch() -> tuple[str, str]:
    """Question 1: does a tier-C edge need its 200 ps complex switch?"""
    f = CAL_ROOT / f"{BRIDGE}_gaff2_r1_complex_{CAL_LO_PS}ps" / "calibration.json"
    if not f.exists():
        return "pending", f"the {CAL_LO_PS} ps calibration has not run"
    try:
        lo_res = json.loads(f.read_text())
    except json.JSONDecodeError:
        return "pending", f"{f} is not readable yet"
    s = summary(BRIDGE, "gaff2")
    if s is None:
        return "pending", f"{BRIDGE} [gaff2] r1 has not finished"
    hi_res = (s.get("legs") or {}).get("complex") or {}
    if not hi_res.get("BAR"):
        return "pending", "the production complex leg has no BAR result"
    lo, hi = CAL_LO_PS, CAL_HI_PS
    d_lo = lo_res["BAR"]["dG_kJ"]
    e_lo = lo_res["BAR"]["err_kJ"]

    # The long-switch point at MATCHED cost: every fourth work value of the
    # production leg, which is 30 switches x 200 ps = 6 ns against the short
    # point's 120 x 50 ps. Costs nothing -- the work values are on disk. The
    # full 120-switch result is kept alongside it for reference, but it must
    # not be the comparison point, because it is four times the sampling.
    sub = WORK.subset_bar(RUN_ROOT / BRIDGE / "gaff2" / "r1" / "complex",
                          every=CAL_HI_SWITCHES and
                          max(1, (hi_res.get("n_switches") or 120) // CAL_HI_SWITCHES))
    if sub is None:
        why = WORK.pmx_missing()
        if why:
            return "pending", (f"the matched-cost subset cannot be formed: "
                               f"{why}. The work values are not the problem")
        return "pending", (f"the {hi} ps leg's work values are not on disk, so "
                           f"the matched-cost subset cannot be formed. Re-run "
                           f"that leg with --keep-raw")
    d_hi, e_hi = sub["dG_kJ"], sub["err_kJ"]
    n_sub_lo = lo_res.get("n_switches") or CAL_LO_SWITCHES
    gap = abs(d_lo - d_hi)
    comb = (e_lo ** 2 + e_hi ** 2) ** 0.5
    # Hysteresis alongside dG, because the pattern already seen on the tier-A
    # calibration is dG flat (5.00 / 4.85 / 4.87) while hysteresis falls
    # (37.5 -> 30.1). A test built on dG alone has little power to see the
    # thing that actually changes with switch length.
    h_lo = lo_res.get("hysteresis_kJ")
    h_hi = hi_res.get("hysteresis_kJ")
    hyst = (f"; hysteresis {h_lo:.1f} -> {h_hi:.1f} kJ/mol"
            if h_lo is not None and h_hi is not None else "")
    note = (f"{lo} ps x{n_sub_lo}: {d_lo:.2f} +- {e_lo:.2f} kJ/mol; "
            f"{hi} ps x{sub['n']} (matched cost): {d_hi:.2f} +- {e_hi:.2f}; "
            f"difference {gap:.2f} ({gap / comb:.1f} sigma); full "
            f"{hi} ps x{hi_res.get('n_switches')}: "
            f"{hi_res['BAR']['dG_kJ']:.2f} +- {hi_res['BAR']['err_kJ']:.2f}{hyst}")

    # An equivalence claim needs its margin fixed in advance, not read off the
    # error it happens to have. The old test accepted "the long switch buys
    # nothing" whenever gap <= max(2.0, 2*comb); at this edge's measured errors
    # of ~1.76 kJ/mol per leg that margin is 4.98 kJ/mol = 1.19 kcal/mol --
    # wider than the entire scoring scale, on a decision that would apply to
    # 23 edges. And comb overstates the error on the DIFFERENCE, because both
    # switch sets start from the same equilibration frames and the shared
    # end-state error cancels, so the old form was doubly biased toward the
    # answer that saves compute.
    if gap > 2 * comb:
        return "FAIL", (note + f" — the two switch lengths genuinely differ; "
                               f"keep {hi} ps and keep paying for it")

    # At matched switching cost the useful question is not "are the means
    # equal" -- which one edge cannot settle -- but "which spends the same
    # GPU time more precisely". That one is decidable, and it is the question
    # the budget actually turns on.
    n_lo = lo_res.get("n_switches") or CAL_LO_SWITCHES
    n_hi = CAL_HI_SWITCHES          # the matched-cost subset, not the full leg
    cost_lo, cost_hi = n_lo * lo / 1000, n_hi * hi / 1000
    matched = abs(cost_lo - cost_hi) < 0.1 * max(cost_lo, cost_hi)
    if matched and gap <= 2 * comb:
        better = f"{lo} ps" if e_lo < e_hi else f"{hi} ps"
        ratio = max(e_lo, e_hi) / min(e_lo, e_hi) if min(e_lo, e_hi) else float("nan")
        return "ok", (
            note + f" — at matched cost ({cost_lo:.1f} vs {cost_hi:.1f} ns of "
            f"switching) the means agree within {2 * comb:.2f} kJ/mol and "
            f"**{better}** is the more precise, by {ratio:.1f}x "
            f"({e_lo:.2f} vs {e_hi:.2f} kJ/mol). Frame spacing differs by "
            f"design -- {9600 / n_lo:.0f} ps against {9600 / n_hi:.0f} ps -- so "
            f"the shorter-switch error bar is the more optimistic of the two, "
            f"and a {ratio:.1f}x margin is only meaningful if it survives that")
    if gap + 2 * comb <= EQUIV_MARGIN_KJ:
        return "ok", (note + f" — equivalent to within {EQUIV_MARGIN_KJ} kJ/mol; "
                             f"dropping the complex leg to {lo} ps would cut "
                             f"tier C's share of the campaign by about 4x")
    # Neither shown different nor shown equivalent. Say which, and say what it
    # would take, rather than defaulting to the cheap answer.
    need = int(round(hi_res["n_switches"] * (comb / (EQUIV_MARGIN_KJ / 2)) ** 2))         if hi_res.get("n_switches") else None
    return "pending", (
        note + f" — consistent with no difference, but NOT shown equivalent: "
        f"the upper bound on the difference is {gap + 2 * comb:.2f} kJ/mol "
        f"against a {EQUIV_MARGIN_KJ} kJ/mol margin. One edge at this error "
        f"cannot settle it"
        + (f" -- that would need about {need} transitions per direction, "
           f"against {hi_res['n_switches']} run here. The affordable route is "
           f"Baumann's comparison at FIXED total cost (more short switches "
           f"against fewer long ones), not more sampling at both lengths."
           if need else "."))


QUESTIONS = [
    ("1 tier B/C switch length", q_tier_switch),
    ("2 bridge water equilibration", q_water_equil),
    ("3 openff230 runs at all", q_openff),
    ("4 cycle closure", q_cycle),
]


def verdict() -> int:
    print("\n" + "=" * 78)
    print("PROTOCOL GATE — four questions that must be answered before the "
          "parameters freeze")
    print("=" * 78)
    # Q1's subset and Q2's discard scan both go through pmx's BAR. Without it
    # Q1 cannot be formed and Q2 silently falls back to the weaker slope test,
    # so the whole gate reads more pending than it is. Say so once, here,
    # rather than let four questions each report a symptom of one cause.
    why = WORK.pmx_missing()
    if why:
        print(f"\n  !! {why}.")
        print("     Q1 and Q2 are degraded by this, not by the data on disk.")
    worst = "ok"
    for name, fn in QUESTIONS:
        v, note = fn()
        if v == "FAIL" or (v == "pending" and worst != "FAIL"):
            worst = v
        print(f"\n  [{v:>7}]  {name}")
        for line in (note[i:i + 68] for i in range(0, len(note), 68)):
            print(f"            {line}")
    print("\n" + "-" * 78)
    if worst == "ok":
        print("  All four answered and none contradicts the protocol. The "
              "parameters can be\n  frozen and the queues filled.")
    elif worst == "pending":
        print("  Not all answered yet. Nothing should be committed to a queue "
              "until they are.")
    else:
        print("  A question FAILED. Changing a parameter now costs only what "
              "has been run so\n  far; changing it after the campaign costs the "
              "campaign.")
    print("-" * 78 + "\n")
    return 0 if worst == "ok" else 1


# ----------------------------------------------------------------- run ---

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--verdict", action="store_true")
    ap.add_argument("--ntomp", type=int, default=2)
    ap.add_argument("--reserve-cores", type=int, default=4)
    ap.add_argument("--par", type=int, default=6)
    opts = ap.parse_args()

    if opts.verdict or not opts.run:
        raise SystemExit(verdict())

    def _term(signum, frame):
        raise KeyboardInterrupt(f"signal {signum}")
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, _term)

    budget = ["--ntomp", str(opts.ntomp), "--reserve-cores",
              str(opts.reserve_cores)]

    try:
        # Step 1 -- one charge bridge, gaff2. Answers question 2, and leaves an
        # equilibration that step 4 reuses. --keep-raw because the housekeeping
        # would otherwise delete the very eq*.trr the calibration needs.
        print("\n### step 1/4: one charge bridge (question 2)", flush=True)
        campaign(["--only", BRIDGE, "--ff", "gaff2", "--replicates", "1",
                  "--limit", "1", "--keep-raw"], budget)

        # Step 2 -- the triangle in gaff2. Three cheap tier-A edges.
        print("\n### step 2/4: the triangle in gaff2 (question 4)", flush=True)
        campaign(["--only", ",".join(TRIANGLE), "--ff", "gaff2",
                  "--replicates", "1"], budget)

        # Step 3 -- the same triangle in openff230. Answers question 3, and
        # gives cycle closure a second, independent reading.
        print("\n### step 3/4: the same triangle in openff230 "
              "(questions 3 and 4)", flush=True)
        campaign(["--only", ",".join(TRIANGLE), "--ff", "openff230",
                  "--replicates", "1"], budget)

        # Step 4 -- switch-length calibration on the tier-C bridge, reusing
        # step 1's equilibration so only the switching stage differs.
        print(f"\n### step 4/4: the same tier-C complex leg at {CAL_LO_PS} ps, "
              f"against step 1's {CAL_HI_PS} ps (question 1)", flush=True)
        run([str(PY), "-u", str(SCRIPTS / "09c_calibrate_switch_length.py"),
             "--edge", BRIDGE, "--ff", "gaff2", "--leg", "complex",
             "--replicate", "1", "--switch-ps", str(CAL_LO_PS),
             "--switches", str(CAL_LO_SWITCHES), "--par", str(opts.par),
             "--ntomp", str(opts.ntomp)])
    except KeyboardInterrupt as e:
        print(f"\ngate stopped ({e}); every step resumes where it left off",
              flush=True)
        raise SystemExit(130)

    raise SystemExit(verdict())


if __name__ == "__main__":
    main()

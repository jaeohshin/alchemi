#!/usr/bin/env python
"""
09n — Decide and run the next piece of protocol work, unattended.

This exists so that the next two days do not depend on anyone, including me,
being awake to read a verdict and pick a branch. The branches are written down
here as code, which has two properties prose does not: it runs without
supervision, and afterwards it can be read to see exactly why each branch was
taken.

    nohup scripts/09n_week_driver.py --serve > logs/driver.log 2>&1 &

--serve loops: decide, run, record, decide again, until there is nothing left
it is allowed to decide. --once does a single cycle. --report prints the
report and changes nothing.

WHAT IT WILL DECIDE BY ITSELF
  - whether to run the gate, and which step of the follow-up plan comes next
  - the remedy for a failed gate question, where a remedy is written down
    below; each remedy is a measurement, never a silent parameter change
  - which edge to spend the next GPU-hours on

WHAT IT WILL NOT DECIDE, AND WHY
  - releasing the 430 held SLURM tasks on ada. That commits a shared cluster
    other people are queued on, in a queue with no fairshare where everything
    submitted afterwards waits behind us. A machine should not make that call
    at 3 a.m.
  - freezing a protocol parameter on the strength of one edge. The gate
    answers whether a parameter COULD change; one edge is not grounds to
    change it for 108. Findings are recorded and left for a person.
  - anything it has no written remedy for. It stops and says so, which is the
    only honest response to a result nobody anticipated.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
STATE = ROOT / "outputs" / "week_decisions.json"
REPORT = ROOT / "outputs" / "week_report.md"
LOCK = ROOT / "outputs" / ".week_driver.lock"
PY = Path(sys.executable)

_spec = importlib.util.spec_from_file_location(
    "_gate", SCRIPTS / "09l_protocol_gate.py")
GATE = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(GATE)

_wspec = importlib.util.spec_from_file_location(
    "_work", SCRIPTS / "09m_work_diagnostics.py")
WORK = importlib.util.module_from_spec(_wspec)
_wspec.loader.exec_module(WORK)

BRIDGE = GATE.BRIDGE
TRIANGLE = GATE.TRIANGLE
# Two more triangles, for cycle closure at n=3 cycles rather than n=1. Both are
# all-tier-A and charge-bridge-free, from the 18 that qualify.
TRIANGLE_2 = ("A_005__A_029", "A_029__A_033", "A_005__A_033")
TRIANGLE_3 = ("A_014__A_019", "A_019__A_046", "A_014__A_046")

BUDGET = ["--ntomp", "2", "--reserve-cores", "4"]


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def load() -> dict:
    if STATE.exists():
        try:
            return json.loads(STATE.read_text())
        except json.JSONDecodeError:
            pass
    return {"log": []}


def save(st: dict) -> None:
    tmp = STATE.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(st, indent=2) + "\n")
    tmp.replace(STATE)


def record(st: dict, kind: str, what: str, why: str, result: str = "") -> None:
    st["log"].append({"at": now(), "kind": kind, "what": what, "why": why,
                      "result": result})
    save(st)
    write_report(st)
    print(f"[{kind}] {what}\n    why: {why}"
          + (f"\n    result: {result}" if result else ""), flush=True)


# ------------------------------------------------------------------ child ---
_child: subprocess.Popen | None = None


def stop_child(grace: float = 150.0) -> None:
    if _child is None or _child.poll() is not None:
        return
    try:
        os.killpg(os.getpgid(_child.pid), signal.SIGTERM)
        _child.wait(timeout=grace)
    except (ProcessLookupError, PermissionError):
        return
    except subprocess.TimeoutExpired:
        try:
            os.killpg(os.getpgid(_child.pid), signal.SIGKILL)
            _child.wait(timeout=30)
        except (ProcessLookupError, PermissionError,
                subprocess.TimeoutExpired):
            pass


def run(cmd: list[str]) -> int:
    global _child
    print(f"\n$ {' '.join(str(c) for c in cmd)}\n", flush=True)
    _child = subprocess.Popen(cmd, cwd=ROOT, start_new_session=True)
    try:
        return _child.wait()
    except KeyboardInterrupt:
        stop_child()
        raise
    finally:
        _child = None


def campaign(extra: list[str]) -> int:
    return run([str(PY), "-u", str(SCRIPTS / "09g_campaign.py"), "--run"]
               + extra + ["--"] + BUDGET)


def done(edge: str, ff: str, rep: int) -> bool:
    return (RUN_ROOT / edge / ff / f"r{rep}" / "edge_summary.json").exists()


# ----------------------------------------------------------------- steps ---
# Each step: a name, the runs it needs, the command that produces them, and
# the question it answers. The first step whose runs are not all present is
# the one that runs next, so a restart resumes rather than repeats.

def plan_steps() -> list[dict]:
    return [
        {"name": "bridge replicates 2 and 3",
         "needs": [(BRIDGE, "gaff2", 2), (BRIDGE, "gaff2", 3)],
         "cmd": ["--only", BRIDGE, "--ff", "gaff2", "--replicates", "2,3"],
         "why": "the first measured replicate spread, on the hardest edge "
                "type in the network. Baumann et al. 2021 make replicate "
                "spread the primary convergence diagnostic and show the "
                "bootstrap error understates the truth; this project runs 3 "
                "replicates on the strength of that paper and has never "
                "measured one. The charge bridge goes first because it is "
                "where a disagreement is most likely to show."},
        {"name": "triangle 1 replicates 2 and 3, gaff2",
         "needs": [(e, "gaff2", r) for e in TRIANGLE for r in (2, 3)],
         "cmd": ["--only", ",".join(TRIANGLE), "--ff", "gaff2",
                 "--replicates", "2,3"],
         "why": "replicate spread on tier A, and cycle closure computed from "
                "replicate means rather than from one run each -- which is "
                "the only way to tell a closure error from replicate noise."},
        {"name": "triangle 2, gaff2 and openff230",
         "needs": [(e, ff, 1) for e in TRIANGLE_2
                   for ff in ("gaff2", "openff230")],
         "cmd": ["--only", ",".join(TRIANGLE_2), "--replicates", "1"],
         "why": "a second independent cycle. One closed cycle says the "
                "arithmetic works; it does not say the network closes."},
        {"name": "triangle 3, gaff2 and openff230",
         "needs": [(e, ff, 1) for e in TRIANGLE_3
                   for ff in ("gaff2", "openff230")],
         "cmd": ["--only", ",".join(TRIANGLE_3), "--replicates", "1"],
         "why": "a third cycle, so the closure errors have a distribution "
                "rather than a value."},
    ]


# --------------------------------------------------------------- remedies ---
# A remedy is a MEASUREMENT, never a silent parameter change. Where there is no
# remedy written down, the driver stops: a result nobody anticipated is not
# something to improvise on unattended.

def remedy_q2(st: dict) -> bool:
    """Bridge water leg not converged -> lengthen whichever knob the work
    values actually indict.

    The first version of this function assumed the answer was equilibration
    and doubled equil_ns_water. That was a guess dressed as a decision, and
    the literature does not support it: no published study prescribes a
    charge-specific equilibration length, and the one per-leg convergence
    dataset (Zhang & Chodera 2023) finds the *complex* leg is the slow one
    and states outright that adding a counterion to balance a charge change
    "does not significantly contribute to slow convergence". Meanwhile
    Gapsys 2021 responded to exactly this symptom -- a convergence measure
    far from zero on a charged ligand -- by lengthening the switch, not the
    equilibration.

    So the remedy now asks the data which it is, using the one diagnostic
    that separates them: work versus transition index. Frames are extracted
    in time order, so that index is simulation time.
    """
    legdir = RUN_ROOT / BRIDGE / "gaff2" / "r1" / "water"
    drifts, why = WORK.leg_drifts(WORK.assess_leg(legdir))

    if drifts is None:
        record(st, "STOP", "cannot choose a remedy for the water leg",
               "BAR Conv is far from zero, but there are no work values on "
               f"disk for {legdir} ({why}), so the drift test cannot run. "
               "Without it the choice between 'equilibrate longer' and "
               "'switch slower' is a coin flip, and both cost real GPU time. "
               "Rerun the leg with --keep-raw so 09m has something to read.")
        return False

    # Read what the leg actually ran at rather than assuming the defaults --
    # the bridge is tier C, so neither knob is at its tier-A value.
    summ = RUN_ROOT / BRIDGE / "gaff2" / "r1" / "edge_summary.json"
    top = json.loads(summ.read_text())
    leg = top.get("legs", {}).get("water", {})
    # Summaries written before 09b recorded equil_ns per leg keep it at the
    # top level, so fall back rather than refusing a run already on disk.
    eq_now = float(leg.get("equil_ns")
                   or top.get("equil_ns_water")
                   or top.get("equil_ns") or 0)
    sw_now = int(leg.get("switch_ps") or 0)
    if not eq_now or not sw_now:
        record(st, "STOP", "cannot choose a remedy for the water leg",
               f"{summ} does not record what the water leg ran at "
               f"(equil_ns={eq_now!r}, switch_ps={sw_now!r}), so 'double it' "
               "has no defined meaning. A person should look.")
        return False

    if drifts:
        knob = f"equil_ns_water {eq_now:g} -> {2 * eq_now:g} ns"
        args = ["--water-equil-ns", f"{2 * eq_now:g}"]
        because = ("the water leg's work values drift with transition index "
                   f"({why}), which is the end state still relaxing while "
                   "the frames were taken (Baumann 2021). Equilibration is "
                   "the knob that fixes that; a slower switch would not. "
                   "Doubling only this leg costs a fraction of doubling both "
                   "-- the complex leg has six times the atoms and no symptom.")
    else:
        knob = f"water switch_ps {sw_now} -> {2 * sw_now} ps"
        args = ["--water-switch-ps", str(2 * sw_now)]
        because = ("the water leg's work values are stationary in transition "
                   f"index ({why}), so the end states are sampled and the "
                   "transitions themselves are too fast to reconcile. This is "
                   "the case Gapsys 2021 met on a charged ligand and answered "
                   "by escalating the switch, not the equilibration. One "
                   "doubling is the first rung of their ladder; their second "
                   "doubling bought almost nothing, so this stops at one "
                   "without a person. The water box is the cheap leg -- the "
                   "same doubling on the complex leg would not be affordable.")

    record(st, "remedy", f"rerun {BRIDGE} water leg: {knob}", because)
    rc = run([str(PY), "-u", str(SCRIPTS / "09b_run_pmx_edge.py"),
              "--edge", BRIDGE, "--ff", "gaff2", "--replicate", "1",
              "--keep-raw"] + args + BUDGET)
    v, note = GATE.q_water_equil()
    record(st, "measured", f"{knob} -> {v}",
           "re-read after the rerun. If Conv is now inside 3 sigma, that knob "
           "was the wrong one and is now right for this edge alone -- it is "
           "still one edge, and freezing a parameter on it is a person's call. "
           "If Conv is still out, neither knob is the problem and the next "
           "step is not more GPU time.", note)
    return rc == 0


REMEDIES = {"2 bridge water equilibration": remedy_q2}


# ---------------------------------------------------------------- report ---

def write_report(st: dict) -> None:
    L = [f"# Protocol week — what was decided, and why", "",
         f"Regenerated by `scripts/09n_week_driver.py`; last change {now()}.",
         "", "## Gate", ""]
    for name, fn in GATE.QUESTIONS:
        v, note = fn()
        L.append(f"- **{name}** — `{v}`  \n  {note}")
    # Closure for every triangle the driver runs, not only the gate's. The
    # gate asks whether a cycle closes at all; the plan asks whether the
    # network does, and that needs each triangle evaluated as it lands.
    L += ["", "## Cycle closure", "",
          "A closure is read against its own error, not against a fixed",
          "tolerance: 1 kcal/mol is the accuracy scale against experiment,",
          "while this is internal precision. Below ~0.25 kcal/mol of error the",
          "test cannot see a 0.5 kcal/mol bias at all, so a small closure with",
          "a large error means *not measured*, not *closes*.", "",
          "| cycle | force field | closure ± σ (kcal/mol) | edges |",
          "|---|---|---|---|"]
    for label, tri in (("triangle 1", TRIANGLE), ("triangle 2", TRIANGLE_2),
                       ("triangle 3", TRIANGLE_3)):
        for ff in ("gaff2", "openff230"):
            res = GATE.cycle_closure(ff, tri)
            if res is None:
                L.append(f"| {label} | `{ff}` | not yet | — |")
            else:
                total, sigma, parts = res
                z = abs(total) / sigma if sigma else float("nan")
                L.append(f"| {label} | `{ff}` | **{total:+.3f} ± {sigma:.3f}** "
                         f"({z:.1f}σ) | {' '.join(parts)} |")

    L += ["", "## Follow-up plan", ""]
    for step in plan_steps():
        have = sum(done(*n) for n in step["needs"])
        mark = "done" if have == len(step["needs"]) else f"{have}/{len(step['needs'])}"
        L.append(f"- **{step['name']}** — {mark}")
    L += ["", "## Decision log", "",
          "| when | kind | what | why |", "|---|---|---|---|"]
    for e in st.get("log", []):
        why = e["why"].replace("\n", " ")
        L.append(f"| {e['at']} | {e['kind']} | {e['what']} | {why} |")
    L += ["", "## Left for a person", "",
          "- The 430 held SLURM tasks on ada stay held. Releasing them "
          "commits a shared cluster in a queue with no fairshare.",
          "- No protocol parameter is frozen or changed on the strength of "
          "one edge. Gate findings are recorded above and left to be acted "
          "on.", ""]
    REPORT.write_text("\n".join(L) + "\n")


# ------------------------------------------------------------------ cycle ---

def cycle(st: dict) -> bool:
    """One decision. Returns True if there is more to do afterwards."""
    verdicts = {name: fn() for name, fn in GATE.QUESTIONS}

    pending = [n for n, (v, _) in verdicts.items() if v == "pending"]
    failed = [n for n, (v, _) in verdicts.items() if v == "FAIL"]

    # A failure outranks everything: carrying on would spend GPU-hours on
    # edges that a parameter change is about to invalidate.
    for name in failed:
        key = f"handled:{name}"
        if st.get(key):
            continue
        st[key] = now()
        save(st)
        fn = REMEDIES.get(name)
        if fn is None:
            record(st, "STOP", f"{name} failed and has no written remedy",
                   "stopping rather than improvising. " + verdicts[name][1])
            return False
        # Propagate the remedy's verdict. A remedy that could not choose, or
        # whose rerun failed, returns False and must stop the driver -- not be
        # swallowed into "handled, carry on".
        return fn(st)

    if pending:
        record(st, "run", "the protocol gate",
               f"still unanswered: {', '.join(pending)}")
        rc = run([str(PY), "-u", str(SCRIPTS / "09l_protocol_gate.py"), "--run"])
        after = {n: fn() for n, fn in GATE.QUESTIONS}
        still = [n for n, (v, _) in after.items() if v == "pending"]
        if still and rc == 0:
            record(st, "STOP", "the gate finished but questions are still "
                   "unanswered", "a step reported success without producing "
                   f"its artifact: {', '.join(still)}")
            return False
        return True

    # Everything answered and nothing failed: work through the plan.
    for step in plan_steps():
        if all(done(*n) for n in step["needs"]):
            continue
        record(st, "run", step["name"], step["why"])
        campaign(step["cmd"])
        return True

    record(st, "idle", "the plan is complete",
           "every gate question is answered and every follow-up step has "
           "landed. What remains needs a person: whether to change a tier "
           "parameter, and whether to release ada's held tasks.")
    return False


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--serve", action="store_true")
    ap.add_argument("--once", action="store_true")
    ap.add_argument("--report", action="store_true")
    opts = ap.parse_args()

    st = load()
    if opts.report or not (opts.serve or opts.once):
        write_report(st)
        print(REPORT.read_text())
        return

    if LOCK.exists():
        try:
            pid = int(LOCK.read_text().strip())
            os.kill(pid, 0)
            raise SystemExit(f"another driver is running (pid {pid})")
        except (ValueError, ProcessLookupError):
            pass
    LOCK.write_text(str(os.getpid()))

    def _term(signum, frame):
        raise KeyboardInterrupt(f"signal {signum}")
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, _term)

    # A cycle that changes nothing is the dangerous case, not a cycle that
    # fails. On 2026-12-23 the gate could not answer question 3 -- both of the
    # runs it needed had been removed from the queue by a retry cap -- so every
    # cycle re-evaluated the same four questions, re-printed the same verdict
    # and started nothing. It did that 47 times, with the GPU at 0%, and looked
    # from the outside exactly like a driver that was working. Stop instead,
    # and say what is stuck, so an idle driver is never mistaken for a busy one.
    STALL_LIMIT = 8
    stalled, last = 0, None
    try:
        while True:
            more = cycle(st)
            if not more or opts.once:
                break
            fingerprint = tuple(sorted(
                (n, v) for n, (v, _) in
                ((name, fn()) for name, fn in GATE.QUESTIONS)))
            done_n = sum(1 for step in plan_steps() for nd in step["needs"]
                         if done(*nd))
            state_now = (fingerprint, done_n)
            stalled = stalled + 1 if state_now == last else 0
            last = state_now
            if stalled >= STALL_LIMIT:
                pend = [n for n, v in fingerprint if v == "pending"]
                record(st, "STOP",
                       f"{STALL_LIMIT} cycles changed nothing",
                       "no gate verdict moved and no run finished, so the "
                       "driver is spinning rather than working. Still "
                       f"unanswered: {', '.join(pend) or 'none'}. Check "
                       "`09g_campaign.py --status` for runs that have hit the "
                       "retry cap -- a run given up on is removed from the "
                       "queue silently, and a gate question that needs it can "
                       "then never be answered.")
                break
            time.sleep(5)
    except KeyboardInterrupt as e:
        stop_child()
        record(st, "stopped", f"driver stopped ({e})",
               "every step resumes where it left off")
    finally:
        LOCK.unlink(missing_ok=True)
        write_report(st)


if __name__ == "__main__":
    main()

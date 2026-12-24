#!/usr/bin/env python
"""
09q — Bring cluster verdicts to the desktop without ever overwriting one.

The desktop is where the data is collected and analysed. Until now it was
collected by `09i_sync_ada.sh pull`, which is

    rsync -az --include='edge_summary.json' ... host:outputs/pmx_runs/ outputs/pmx_runs/

and that is a loaded gun. rsync decides by size and mtime, so if two sites ever
computed the same (edge, ff, replicate) -- by a mistake in the work split, by a
deliberate cross-site check, or by someone running 09g by hand in the wrong
terminal -- the newer file wins and the other number is gone, with nothing
printed and nothing left to notice later. The analysis would then run on a
silent mixture of two sites, which is the one failure mode that cannot be found
afterwards from the files.

So nothing is ever written over. Incoming files land in a staging tree, every
one of them is compared against what is already here, and only runs the desktop
does NOT have are merged. A run both sites computed is reported and left in
staging, both copies intact, for a person to look at. Staging mirrors /gpfs
(rsync --delete), so a run moved aside there disappears from staging too.

    scripts/09q_collect.py                 # stage and report, change nothing
    scripts/09q_collect.py --apply         # ...and merge the new runs only
    scripts/09q_collect.py --no-fetch      # re-report from what is staged

THE CONFLICT REPORT IS ALSO THE MEASUREMENT. Two sites computing the same run
from identical inputs and identical seeds is how this project answers "does the
syntax build agree with ada's" -- see notes/03_protocol_and_principles.md. A conflict here is therefore
not always a mistake; it is sometimes the experiment. The report prints both
numbers, their difference, and whether that difference is inside the combined
error, so the answer can be read straight off it either way.

WHAT THIS DOES NOT DO: decide which of two conflicting numbers is right. It
cannot. A difference inside combined error is consistent, not identical, and
with one pair per run the test only has power against gross disagreement -- a
real site effect smaller than the replicate spread would pass unnoticed. Taking
several replicates per site is what gives that test teeth, and that is a
campaign decision, not something a merge tool can arrange.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
STAGE_ROOT = ROOT / "outputs" / "incoming"

# Where results come from. Both ada and syntax write into the same /gpfs
# checkout -- measured: 200 lock races between them, exactly one winner every
# time -- so they are ONE source, not two, and fetching from either host sees
# all of it. ada is named first only because it is the longer-standing alias.
POOLS = {
    "gpfs": (os.environ.get("ADA_HOST", "ada-jaeohshin"),
             "/gpfs/jaeohshin/work/alchemi"),
}

# The small files worth carrying. Trajectories stay where they ran: ~0.5 GB per
# leg, needed only by the machine that wrote them.
#
# work_fwd.dat / work_rev.dat are here because the desktop is this project's
# analysis site and 09m -- the diagnostic that says whether a far-from-zero BAR
# Conv means the end state was still relaxing or the switch was too fast --
# reads nothing else. Without them a cluster run arrives as a number that cannot
# be questioned. They are one float per switch, ~9 KB a leg.
#
# Only edge_summary.json sits at the run level; the rest are per leg, under
# complex/ and water/. The merge below therefore walks the run, and did not
# before: results.txt and calibration.json were named here from the start and
# never actually copied, because `src_dir / w` for them pointed at nothing.
WANTED = ("edge_summary.json", "results.txt", "calibration.json",
          "work_fwd.dat", "work_rev.dat")

# What makes two summaries the same RESULT. Wall time, core counts, host and
# build differ between sites by definition and must not count as disagreement,
# or every single cross-site pair would read as a conflict.
RESULT_FIELDS = ("ddG_BAR_kcal", "ddG_BAR_err_kcal", "ddG_CGI_kcal",
                 "ddG_JARZ_kcal", "n_switches", "switch_ps", "equil_ns")

# Protocol provenance. Two sites that ran one edge under different arms have
# not computed the same thing, however close the two numbers land, so a
# difference here is a conflict and not a site comparison. Compared only where
# BOTH sides carry a value: a run written before 09b recorded the field says
# nothing about its arm, and silence must not read as disagreement.
PROVENANCE_FIELDS = ("state_b_minimised", "equil_ns_complex", "equil_ns_water")

# The campaign log is the only place a run built before 2026-12-23 records
# which protocol arm it belongs to. 09a's command line is echoed into it, so
# --minimise-end-states is there verbatim, and 09b prints "state B was
# minimised" when eq1 starts from em1.gro. The summary did not carry that, the
# job log records the edge but not the flag, and em1.gro is removed by tidy --
# so without this log the five --minimise-end-states runs are, on the analysis
# machine, indistinguishable from baseline. 09b now writes the field itself;
# this exists to repair the runs that predate it.
CAMPAIGN_LOG_REL = "logs/campaign"
BSTATE_MARKERS = ("--minimise-end-states", "state B was minimised")


def campaign_log_name(key: str) -> str:
    edge, ff, rep = key.split(":")
    return f"{edge}_{ff}_{rep}.log"


def arm_from_log(log: Path) -> int | None:
    """Was this run built with --minimise-end-states? None if we cannot tell."""
    try:
        text = log.read_text(errors="replace")
    except OSError:
        return None
    return int(any(m in text for m in BSTATE_MARKERS))


def sh(cmd: list[str]) -> int:
    print("$ " + " ".join(cmd))
    return subprocess.call(cmd, cwd=ROOT)


def fetch(pool: str) -> int:
    """rsync the small files into staging -- never into outputs/pmx_runs."""
    host, remote = POOLS[pool]
    dest = STAGE_ROOT / pool
    dest.mkdir(parents=True, exist_ok=True)
    # --delete: staging must mirror /gpfs, not accumulate. A run moved out of
    # /gpfs outputs/pmx_runs (to pmx_runs_earlier) used to stay here, and on
    # 2026-12-24 --apply merged eight such runs back into slots they had been
    # moved out of, because to this script an empty slot plus a staged copy is
    # a new run. Only staging is pruned; outputs/pmx_runs is never touched by
    # rsync. The campaign logs below are fetched separately into this tree, so
    # they are protected from this delete, as is everything --exclude=* skips.
    cmd = ["rsync", "-az", "--delete", "--info=stats1",
           "--filter=P _campaign_logs/", "--include=*/"]
    cmd += [f"--include={w}" for w in WANTED]
    cmd += ["--exclude=*", f"{host}:{remote}/outputs/pmx_runs/", f"{dest}/"]
    rc = sh(cmd)
    if rc != 0:
        return rc
    # The campaign logs, separately: they live outside outputs/pmx_runs, and
    # they are the only record of a pre-2026-12-23 run's protocol arm. A few
    # hundred KB, so no reason to be selective about which.
    logs = STAGE_ROOT / pool / "_campaign_logs"
    logs.mkdir(parents=True, exist_ok=True)
    return sh(["rsync", "-az", "--info=stats1",
               f"{host}:{remote}/{CAMPAIGN_LOG_REL}/", f"{logs}/"])


def runs_in(tree: Path) -> dict[str, Path]:
    """Every run under a tree, keyed edge:ff:rN."""
    out = {}
    for f in tree.glob("*/*/r*/edge_summary.json"):
        rep = f.parent.name
        out[f"{f.parents[2].name}:{f.parents[1].name}:{rep}"] = f
    return out


def load(p: Path) -> dict | None:
    try:
        return json.loads(p.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def num(d: dict, k: str):
    v = d.get(k)
    return v if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def compare(a: dict, b: dict) -> tuple[bool, list[str]]:
    """Do these two summaries report the same result? And where do they differ?"""
    diffs = []
    for k in RESULT_FIELDS:
        x, y = a.get(k), b.get(k)
        if x is None and y is None:
            continue
        if x != y:
            diffs.append(k)
    for k in PROVENANCE_FIELDS:
        x, y = a.get(k), b.get(k)
        if x is None or y is None:
            continue
        if x != y:
            diffs.append(k)
    return (not diffs), diffs


def site_of(d: dict) -> str:
    prov = d.get("provenance") or {}
    return (prov.get("site") or prov.get("host")
            or "unrecorded (run before provenance was kept)")


def agreement(a: dict, b: dict) -> str:
    """Whether two ddG values are consistent, in the only terms available."""
    xa, xb = num(a, "ddG_BAR_kcal"), num(b, "ddG_BAR_kcal")
    ea, eb = num(a, "ddG_BAR_err_kcal"), num(b, "ddG_BAR_err_kcal")
    if xa is None or xb is None:
        return "no BAR value on one side, so no comparison"
    d = xb - xa
    if ea is None or eb is None:
        return f"difference {d:+.3f} kcal/mol (no error on one side)"
    comb = math.hypot(ea, eb)
    if comb == 0:
        return f"difference {d:+.3f} kcal/mol (zero combined error)"
    z = abs(d) / comb
    verdict = "consistent" if z <= 2 else "NOT consistent"
    return (f"difference {d:+.3f} +- {comb:.3f} kcal/mol = {z:.2f} sigma "
            f"-> {verdict} at 2 sigma")


def carry(src_dir: Path, dst_dir: Path, rel: Path, announce_existing: bool) -> int:
    """Copy the wanted files of one run, never over one already here.

    Walks the run, because only edge_summary.json is at the run level and the
    rest live under complex/ and water/. Returns how many files were written.
    """
    n = 0
    for s in sorted({p for w in WANTED for p in src_dir.rglob(w)}):
        leg_rel = s.relative_to(src_dir)
        dst = dst_dir / leg_rel
        # Guarded again at the last moment: between the scan above and here, a
        # local worker could have finished this very run. Cheap to check, and
        # the whole point of this script.
        if dst.exists():
            if announce_existing:
                print(f"  !! {rel}/{leg_rel} appeared while merging -- left alone")
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(s, dst)
        n += 1
    return n


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--apply", action="store_true",
                    help="merge the runs the desktop does not have. Runs that "
                         "both sites computed are never merged, with or "
                         "without this flag.")
    ap.add_argument("--no-fetch", action="store_true",
                    help="report on what is already staged, fetch nothing")
    ap.add_argument("--pool", default="gpfs", choices=sorted(POOLS))
    opts = ap.parse_args()

    if not opts.no_fetch and fetch(opts.pool) != 0:
        print("rsync failed; nothing staged, nothing merged", file=sys.stderr)
        return 1

    stage = STAGE_ROOT / opts.pool
    if not stage.exists():
        print(f"nothing staged under {stage}")
        return 0

    here, there = runs_in(RUN_ROOT), runs_in(stage)
    new, same, conflict, unreadable = [], [], [], []

    for key in sorted(there):
        inc = load(there[key])
        if inc is None:
            unreadable.append(key)
            continue
        if key not in here:
            new.append(key)
            continue
        loc = load(here[key])
        if loc is None:
            unreadable.append(key)
            continue
        ok, diffs = compare(loc, inc)
        (same if ok else conflict).append((key, loc, inc, diffs))

    print(f"\n== staged from {opts.pool}: {len(there)} run(s)")
    print(f"   {len(new)} not here yet, {len(same)} already here and agreeing, "
          f"{len(conflict)} computed at both sites, {len(unreadable)} unreadable")

    if conflict:
        print("\n== computed at both sites -- NOT merged, both copies kept")
        for key, loc, inc, diffs in conflict:
            print(f"\n  {key}")
            print(f"    here  [{site_of(loc)}]: "
                  f"BAR {num(loc, 'ddG_BAR_kcal')} +- {num(loc, 'ddG_BAR_err_kcal')}")
            print(f"    there [{site_of(inc)}]: "
                  f"BAR {num(inc, 'ddG_BAR_kcal')} +- {num(inc, 'ddG_BAR_err_kcal')}")
            print(f"    {agreement(loc, inc)}")
            print(f"    fields that differ: {', '.join(diffs)}")
            print(f"    the incoming copy stays at {there[key].relative_to(ROOT)}")
        print("\n  If this pair was deliberate, it is a site comparison and the")
        print("  line above is its result. If it was not, the work split let two")
        print("  sites onto one run and that is the thing to fix -- not this file.")

    if unreadable:
        print(f"\n== unreadable, skipped: {', '.join(unreadable)}")

    if new:
        print(f"\n== new here" + ("" if opts.apply else " (not merged; pass --apply)"))
        for key in new:
            d = load(there[key]) or {}
            v = num(d, "ddG_BAR_kcal")
            print(f"  {key:46s} BAR {v if v is not None else '--'}"
                  f"  [{site_of(d)}]")

    merged = 0
    if opts.apply and new:
        for key in new:
            src_dir = there[key].parent
            rel = src_dir.relative_to(stage)
            dst_dir = RUN_ROOT / rel
            dst_dir.mkdir(parents=True, exist_ok=True)
            carry(src_dir, dst_dir, rel, announce_existing=True)
            merged += 1
        print(f"\n== merged {merged} run(s) into outputs/pmx_runs")

    # Backfill. A run already here and agreeing can still be missing its
    # per-leg diagnostic files -- because it predates them, or because the
    # merge used to look for them only at the run level and so never copied
    # any. The result is not in question for these; that is what "agreeing"
    # means. Carrying what they lack adds evidence and changes no number.
    # Conflicts are left completely alone, as the rest of this script promises.
    if opts.apply and same:
        filled = {}
        for key, _loc, _inc, _diffs in same:
            src_dir = there[key].parent
            rel = src_dir.relative_to(stage)
            n = carry(src_dir, RUN_ROOT / rel, rel, announce_existing=False)
            if n:
                filled[key] = n
        if filled:
            print("\n== backfilled diagnostic files onto runs already here")
            for key, n in sorted(filled.items()):
                print(f"  {key:46s} {n} file(s)")

    # Which protocol arm each run belongs to. 09b records it from 2026-12-23
    # on; every run before that is silent about it, and a run that cannot say
    # which protocol produced it is not a replicate of anything -- 09j pooled
    # six replicates of A_020__A_050 from three different arms into one mean
    # because nothing on disk distinguished them. Repaired from the campaign
    # log, the only surviving witness, and stamped with where it came from so
    # the field is never mistaken for one the run itself wrote.
    if opts.apply:
        logs = STAGE_ROOT / opts.pool / "_campaign_logs"
        stamped = []
        for key, path in sorted(runs_in(RUN_ROOT).items()):
            d = load(path)
            if d is None or "state_b_minimised" in d:
                continue
            # A run computed here has its campaign log here; one computed on
            # the cluster has it in the staged copy. Try both, nearest first.
            name = campaign_log_name(key)
            src = next((p for p in (ROOT / CAMPAIGN_LOG_REL / name,
                                    logs / name) if p.exists()), None)
            arm = arm_from_log(src) if src else None
            if arm is None:
                continue
            d["state_b_minimised"] = arm
            d["state_b_minimised_source"] = (
                f"backfilled by 09q from {src.relative_to(ROOT)}; the run's "
                f"own summary predates the field and em1.gro was already "
                f"tidied")
            path.write_text(json.dumps(d, indent=2) + "\n")
            stamped.append((key, arm))
        on = [k for k, a in stamped if a]
        if stamped:
            print(f"\n== protocol arm backfilled onto {len(stamped)} run(s) "
                  f"from the campaign log")
            if on:
                print(f"  --minimise-end-states: {', '.join(on)}")
            else:
                print("  none of them used --minimise-end-states")

    if conflict:
        print("\nexit 2: at least one run was computed at both sites")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

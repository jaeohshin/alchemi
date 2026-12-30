#!/usr/bin/env python
"""
09g — The campaign queue: run the whole network unattended, and survive.

This replaces the ad-hoc bash loop that drove the pilot edges. 1080 runs
(108 edges x 2 force fields x 5 replicates) cannot be driven by a shell loop
in a terminal, for four reasons that each cost real time when they bite:

  - a reboot, a killed terminal or a power cut takes the loop with it, and
    nothing on disk says how far it got;
  - one broken edge either stops everything behind it or is retried forever;
  - two sites (desktop and ada) racing on the same edge waste a GPU-day each;
  - the raw trajectories are ~1 GB per equilibration, and nothing deletes
    them.

What is deliberately NOT in the state file: progress. Whether a run is done
is answered by its edge_summary.json, on disk, every time -- the same source
the README status block reads. A queue that kept its own idea of "done" could
disagree with the files, and then one of the two would be a lie. The state
file holds only what the files cannot say: how many times a run has failed,
what the error was, and which site holds the lock.

    # one pass: take runs until none are left, then exit
    .local/alchemi_env/bin/python scripts/09g_campaign.py --run

    # what would be taken next, and why
    .local/alchemi_env/bin/python scripts/09g_campaign.py --list
    .local/alchemi_env/bin/python scripts/09g_campaign.py --status

ACROSS SITES (since 2026-12-24). The lock below works on one filesystem. What
keeps the desktop, ada and syntax off each other's runs is 09v_claims.py: one
record on /gpfs of who has taken which run, which every worker asks before it
starts and writes to when it finishes. It is on unless --no-claims is given.
A worker that cannot reach the record does not start a run.

Ordering is replicate-major: every edge at replicate 1 before any edge gets a
replicate 2. A complete network at n=1 closes all 54 cycles and can be
submitted; a third of the network at n=3 cannot. Within a replicate, cheap
tiers go first, so results accumulate early.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import signal
import socket
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
PLAN = ROOT / "outputs" / "network" / "production_plan.csv"
STATE = RUN_ROOT / "campaign_state.json"
PY = Path(sys.executable)

# Must match 09b's own constant: an edge that refused before doing any work.
REFUSED_BEFORE_WORK = 3


def _load(name: str, path: Path):
    """Import a script whose file name starts with a digit."""
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# The record of who has taken which run, shared by all three sites.
CLAIMS = _load("claims09v", SCRIPTS / "09v_claims.py")

FFS = ("gaff2", "openff230")
# Five since 2026-12-24 (configs/work_split.json: the desktop owns replicate 1,
# the /gpfs pool 2-5). It stayed at 3 here for some hours after the decision,
# so a worker started without --replicates would have stopped at three.
N_REPLICATES = 5
TIER_ORDER = {"A_standard": 0, "B_extended": 1, "C_heavy": 2}


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def load_state() -> dict:
    if STATE.exists():
        try:
            return json.loads(STATE.read_text())
        except json.JSONDecodeError:
            bad = STATE.with_suffix(".json.corrupt")
            STATE.replace(bad)
            print(f"state file was unreadable, moved to {bad}", file=sys.stderr)
    return {"attempts": {}}


def save_state(state: dict) -> None:
    # Written through a temp file in the same directory: a crash mid-write
    # must not leave a half-written state file, because the retry counts in
    # it are the only thing standing between a broken edge and an infinite
    # loop over it.
    tmp = STATE.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(state, indent=2) + "\n")
    tmp.replace(STATE)


def plan_rows() -> list[dict]:
    with PLAN.open() as fh:
        return list(csv.DictReader(fh))


def run_dir(edge: str, ff: str, rep: int) -> Path:
    return RUN_ROOT / edge / ff / f"r{rep}"


def is_done(edge: str, ff: str, rep: int) -> bool:
    return (run_dir(edge, ff, rep) / "edge_summary.json").exists()


# ------------------------------------------------------------ work split ---
# Which pool of machines this worker belongs to, and whether the replicates it
# is about to take belong to that pool. The pool is DERIVED, from the
# filesystem the runs live on, because that is precisely what decides whether
# this worker's locks are visible to another -- a hostname list would have to
# be maintained by hand and would be wrong the first time a node was renamed.

SPLIT = ROOT / "configs" / "work_split.json"


def pool_id() -> str:
    """gpfs or desktop. Same answer as 00f_env.sh's ALCHEMI_POOL, derived the
    same way, so a shell worker and a python worker cannot disagree."""
    return "gpfs" if str(RUN_ROOT).startswith("/gpfs/") else "desktop"


def split_warning(pool: str, reps: tuple[int, ...]) -> str | None:
    """A sentence to print, or None if this pool owns everything it is taking.

    Deliberately not a refusal. The protocol gate runs replicates 2 and 3 on
    the desktop to measure replicate spread, which crosses the line on purpose,
    and refusing would have killed that measurement rather than protected it.
    What makes a duplicate harmless is 09q, which will not merge a run both
    pools computed; this only makes it loud at the moment it is started.
    """
    try:
        cfg = json.loads(SPLIT.read_text())
    except (OSError, json.JSONDecodeError):
        return None
    owned = set(cfg.get("replicates", {}).get(pool, []))
    exempt = set(cfg.get("exempt", {}).get("replicates", []))
    elsewhere = {r: who for who, rs in cfg.get("replicates", {}).items()
                 for r in rs if who != pool}
    stray = [r for r in reps if r not in owned and r not in exempt]
    if not stray:
        return None
    who = ", ".join(sorted({elsewhere.get(r, "nobody") for r in stray}))
    return (f"replicate(s) {', '.join(str(r) for r in stray)} are assigned to "
            f"{who}, not to this pool ({pool}). If that is deliberate -- the "
            f"gate does it on purpose -- carry on; 09q will not merge a run "
            f"two pools computed. If it is not, stop before the GPU time is "
            f"spent. configs/work_split.json is the assignment.")


# ---------------------------------------------------------------- locking ---
# A lock is a directory, because mkdir is atomic on every filesystem this
# project touches, including the gpfs mount shared between ada's nodes. The
# pid inside it is only meaningful on the host that wrote it; a lock from
# another host is left alone unless it is older than --steal-after, since
# there is no way from here to ask that host whether its process is alive.
#
# WHAT THIS LOCK CANNOT DO: coordinate the desktop with ada. The lock lives in
# the run's own directory, and the two sites have separate filesystems -- /data
# here, /gpfs there -- so neither can see the other's locks. Proved by doing
# it: ada's first worker took A_018__A_035:gaff2:r1 while the desktop was 40
# minutes into that exact run. Across sites the work is divided by --shard,
# below, and the lock is what keeps two workers on the SAME filesystem apart.

def lock_path(edge: str, ff: str, rep: int) -> Path:
    return run_dir(edge, ff, rep) / ".lock"


def read_lock(p: Path) -> dict | None:
    f = p / "owner.json"
    try:
        return json.loads(f.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


# One sacct call per distinct job id, not per lock. queue() asks about every
# (edge, ff, replicate) it considers -- 1080 of them for the full network at 5
# replicates -- and an uncached subprocess each would turn --status into a
# two-minute command. The answers are only read while a queue is being built,
# which is seconds, so caching inside one run is safe; a long-lived --serve
# process builds a new queue each cycle and a stale "this job is over" would
# only ever make it steal a lock whose job is, in fact, over.
_SACCT_CACHE: dict[str, bool | None] = {}


def slurm_job_over(site: str) -> bool | None:
    """Has the SLURM job that took this lock finished? None = cannot tell.

    The pid in a lock is only meaningful on the host that wrote it, so a worker
    on any other node had to fall back to --steal-after, 36 hours. That is the
    right default for a lock we know nothing about, and far too patient for one
    whose owner SLURM can be asked about directly: a requeued, preempted,
    scancelled or node-failed task leaves its lock behind -- measured, on
    2026-12-23, after `scontrol requeue` on two tasks -- and every other node
    then refused that run for a day and a half.

    The site string carries the job id (09h passes "${ALCHEMI_SITE}-${JOB_ID}"),
    and sacct answers from any node. Unknown job, no sacct, or any error means
    None and the caller keeps the patient behaviour.
    """
    m = re.search(r"-(\d+)$", site or "")
    if not m:
        return None
    jid = m.group(1)
    if jid in _SACCT_CACHE:
        return _SACCT_CACHE[jid]
    _SACCT_CACHE[jid] = None          # so an exception below is not retried 1080 times
    try:
        r = subprocess.run(["sacct", "-n", "-X", "-j", jid, "-o", "State"],
                           capture_output=True, text=True, timeout=20)  # noqa: E501
    except (OSError, subprocess.SubprocessError):
        return None
    if r.returncode != 0:
        return None
    states = [line.strip().split()[0] for line in r.stdout.splitlines() if line.strip()]
    if not states:
        return None
    alive = {"RUNNING", "PENDING", "REQUEUED", "REQUEUE_HOLD", "RESIZING",
             "SUSPENDED", "COMPLETING", "CONFIGURING"}
    _SACCT_CACHE[jid] = not any(st in alive for st in states)
    return _SACCT_CACHE[jid]


def lock_state(edge: str, ff: str, rep: int, steal_after_h: float,
               site: str | None = None) -> tuple[str, dict | None]:
    """free / held / stale — and the owner record when there is one."""
    p = lock_path(edge, ff, rep)
    if not p.exists():
        return "free", None
    owner = read_lock(p)
    if owner is None:
        return "stale", None
    # A lock taken by *this* SLURM job, on whatever node it ran on last time.
    # Only the same job id can match and a job id is unique, so this is the
    # requeue case and nothing else: the job is back and the lock is its own.
    if site and owner.get("site") == site:
        return "stale", owner
    if owner.get("host") == socket.gethostname():
        return ("held" if pid_alive(int(owner.get("pid", -1))) else "stale"), owner
    try:
        age_h = (time.time() - p.stat().st_mtime) / 3600
    except OSError:
        return "stale", owner
    # Not our host and not our job: ask SLURM before falling back to patience,
    # but not for a lock taken minutes ago -- that one is live until shown
    # otherwise, and it is the common case.
    if age_h > 0.1 and slurm_job_over(owner.get("site", "")):
        return "stale", owner
    return ("stale" if age_h > steal_after_h else "held"), owner


def take_lock(edge: str, ff: str, rep: int, site: str, steal_after_h: float) -> bool:
    p = lock_path(edge, ff, rep)
    p.parent.mkdir(parents=True, exist_ok=True)
    state, owner = lock_state(edge, ff, rep, steal_after_h, site)
    if state == "held":
        return False
    if state == "stale":
        who = (f"{owner.get('site')} pid {owner.get('pid')}"
               if owner else "an unreadable lock")
        print(f"    stealing a stale lock from {who}")
        for f in p.glob("*"):
            f.unlink(missing_ok=True)
        p.rmdir()
    try:
        p.mkdir()
    except FileExistsError:
        return False          # another process got there first
    (p / "owner.json").write_text(json.dumps(
        {"host": socket.gethostname(), "site": site, "pid": os.getpid(),
         "taken": now()}, indent=2))
    return True


def drop_lock(edge: str, ff: str, rep: int) -> None:
    p = lock_path(edge, ff, rep)
    if p.exists():
        for f in p.glob("*"):
            f.unlink(missing_ok=True)
        try:
            p.rmdir()
        except OSError:
            pass


# ------------------------------------------------------------------ queue ---

def shard_of(key: str, n: int) -> int:
    """Which worker owns this run, out of n.

    Hashed rather than striped by position, so the three shards get a mix of
    tiers instead of one worker inheriting every heavy edge. sha256 because
    Python's hash() is salted per process and would reshard on every restart,
    sending two workers at the same run.
    """
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:4], "big") % n


def queue(rows: list[dict], state: dict, max_failures: int,
          steal_after_h: float, ff_filter: str | None,
          reps: tuple[int, ...], only: set[str] | None = None,
          shard: tuple[int, int] | None = None,
          site: str | None = None,
          claimed: dict | None = None,
          ff_major: bool = False,
          reverse: bool = False,
          only_order: dict[str, int] | None = None) -> list[dict]:
    """The runs this worker could take now, in the order it would take them.

    claimed is the shared record (09v): a run somebody else has taken or
    finished is left out, and a run this very site holds already -- a requeued
    SLURM job, a restarted desktop worker -- is put first, so that a worker
    returns to what it left before it starts anything new.

    ff_major puts the whole of one force field before the other (the order
    decided on 2026-12-24: the network once in gaff2, then once in openff230).
    reverse takes the heaviest tier first; the desktop uses it, because its
    4090 loses least on the long edges, and so it and the clusters work
    towards each other from the two ends of the list.
    """
    out = []
    for rep in reps:
        batch = []
        for row in rows:
            edge, tier = row["edge_id"], row["tier"]
            if only and edge not in only:
                continue
            for ff in FFS:
                if ff_filter and ff != ff_filter:
                    continue
                key = f"{edge}:{ff}:r{rep}"
                if shard and shard_of(key, shard[1]) != shard[0]:
                    continue
                if is_done(edge, ff, rep):
                    continue
                att = state["attempts"].get(key, {})
                if att.get("failures", 0) >= max_failures:
                    continue
                cl = (claimed or {}).get(key)
                if cl and (cl.get("state") == "done" or cl.get("site") != site):
                    continue
                lk, owner = lock_state(edge, ff, rep, steal_after_h, site)
                if lk == "held":
                    continue
                batch.append({"edge": edge, "ff": ff, "replicate": rep,
                              "tier": tier, "key": key,
                              "failures": att.get("failures", 0),
                              "lock": lk, "mine": bool(cl)})
        if only_order:
            batch.sort(key=lambda j: (only_order.get(j["edge"], 9999), j["ff"]))
        else:
            batch.sort(key=lambda j: (TIER_ORDER.get(j["tier"], 9), j["edge"], j["ff"]))
        if reverse:
            batch.reverse()
        # list.sort is stable, so each of these keeps the order made above
        # inside the groups it forms.
        if ff_major:
            batch.sort(key=lambda j: FFS.index(j["ff"]))
        batch.sort(key=lambda j: not j["mine"])
        out += batch
    return out


# ------------------------------------------------------------ housekeeping ---
# Kept, because the work values are the measurement and must stay re-analysable
# without re-running anything: switch*/dhdl*.xvg, results.txt, the summaries,
# every mdp and topology. Deleted, because they are reproducible from those and
# cost ~1 GB per equilibration: the equilibrium trajectories, the extracted
# frames, and the per-switch mdrun leftovers.
TIDY_GLOBS = ("eq?.trr", "eq?.xtc", "frames?/*", "switch??/s*.tpr",
              "switch??/s*.trr", "switch??/s*.edr", "switch??/s*.log",
              "switch??/s*.cpt", "switch??/s*.gro", "switch??/s*.xtc")


def tidy(edge: str, ff: str, rep: int, dry: bool = False) -> int:
    """Delete reproducible bulk from a finished run. Returns bytes freed."""
    base = run_dir(edge, ff, rep)
    if not (base / "edge_summary.json").exists():
        return 0                      # never tidy a run that is not finished
    freed = 0
    for leg in ("complex", "water"):
        d = base / leg
        if not d.exists():
            continue
        for pat in TIDY_GLOBS:
            for f in d.glob(pat):
                if not f.is_file():
                    continue
                try:
                    freed += f.stat().st_size
                    if not dry:
                        f.unlink()
                except OSError:
                    pass
        if not dry:
            for sub in list(d.glob("frames?")):
                try:
                    sub.rmdir()
                except OSError:
                    pass
    return freed


def human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} PB"


# -------------------------------------------------------------- execution ---

# The child of the moment, so that an interrupted worker can stop its gmx
# processes before it lets go of the lock. Releasing a lock while mdrun is
# still writing into that directory is worse than leaving a stale one: another
# worker would take the run and two mdruns would share the files.
_child: subprocess.Popen | None = None


def step(script: str, args: list[str], log) -> int:
    global _child
    cmd = [str(PY), "-u", str(SCRIPTS / script)] + args
    log.write(f"\n$ {' '.join(cmd)}\n")
    log.flush()
    # start_new_session puts the child and everything it spawns -- 09b, and the
    # gmx processes under it -- in one process group that can be signalled as a
    # unit. Without it, killing the worker leaves a dozen orphaned mdruns.
    _child = subprocess.Popen(cmd, cwd=ROOT, stdout=log,
                              stderr=subprocess.STDOUT, start_new_session=True)
    try:
        return _child.wait()
    except KeyboardInterrupt:
        # Stop the group HERE, while the handle is still set. Clearing _child
        # in a finally and stopping the group further up the stack does not
        # work: the finally runs as the exception propagates, so the caller
        # finds _child already None and the gmx processes are orphaned -- the
        # worker exits, the lock is released, and mdrun keeps writing into a
        # directory the next worker is free to take.
        stop_child()
        raise
    finally:
        _child = None


def stop_child(grace: float = 120.0) -> None:
    """SIGTERM the child's whole process group and wait for it to go.

    GROMACS writes a checkpoint when it is asked to stop, so the grace period
    buys back the sampling since the last automatic one; mdrun is then resumed
    with -cpi by whichever worker takes the run next.
    """
    if _child is None or _child.poll() is not None:
        return
    try:
        os.killpg(os.getpgid(_child.pid), signal.SIGTERM)
    except (ProcessLookupError, PermissionError):
        return
    try:
        _child.wait(timeout=grace)
    except subprocess.TimeoutExpired:
        print("    child did not stop in time; killing it", flush=True)
        try:
            os.killpg(os.getpgid(_child.pid), signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass
        try:
            _child.wait(timeout=30)
        except subprocess.TimeoutExpired:
            pass


def settle_claim(claims, key: str, site: str, finished: bool) -> None:
    """Record a finished run, or give an unfinished one back.

    Neither may stop the worker. If the record cannot be reached, a finished
    run on the desktop is recorded later by 09w, which looks at the results on
    disk; an unfinished one is given back by 09w when it finds the process
    gone. On a cluster the record is a local directory and this cannot fail
    that way.
    """
    for attempt in range(3):
        try:
            if finished:
                claims.done(key, site)
            else:
                claims.release(key, site)
            return
        except CLAIMS.Unreachable as e:
            print(f"  {key}: the shared record could not be reached ({e})",
                  flush=True)
            time.sleep(30)
    print(f"  {key}: left for 09w_dispatch.py to put right", flush=True)


def run_one(job: dict, state: dict, opts: argparse.Namespace,
            claims=None) -> bool | None:
    """Run one job. True finished, False failed, None not started at all.

    None matters to the caller: a run that somebody else holds was not an
    attempt, and must not use up --limit.
    """
    edge, ff, rep = job["edge"], job["ff"], job["replicate"]
    if not take_lock(edge, ff, rep, opts.site, opts.steal_after):
        print(f"  {job['key']}: locked by another worker, skipping")
        return None
    if claims is not None:
        try:
            mine, who = claims.take(job["key"], opts.site)
        except CLAIMS.Unreachable as e:
            drop_lock(edge, ff, rep)
            print(f"  {job['key']}: the shared record on /gpfs could not be "
                  f"reached ({e}). Not starting: not knowing is not the same "
                  f"as free. Trying again in 5 minutes.", flush=True)
            time.sleep(300)
            return None
        if not mine:
            drop_lock(edge, ff, rep)
            what = "finished" if who.get("state") == "done" else "taken"
            print(f"  {job['key']}: {what} by {who.get('site')}, skipping",
                  flush=True)
            return None

    logdir = ROOT / "logs" / "campaign"
    logdir.mkdir(parents=True, exist_ok=True)
    logfile = logdir / f"{edge}_{ff}_r{rep}.log"
    common = ["--edge", edge, "--ff", ff, "--replicate", str(rep)]
    t0 = time.time()
    print(f"  {job['key']} [{job['tier']}] starting — log {logfile}", flush=True)

    try:
        with logfile.open("a") as log:
            log.write(f"\n===== {now()} on {opts.site} "
                      f"(attempt {job['failures'] + 1}) =====\n")
            # State-B minimisation is 09a's default since 2026-12-24 and its
            # --minimise-end-states flag is gone, so there is nothing to pass:
            # sending it would make 09a exit on an unknown argument. The
            # option is still accepted here so that an old command line or
            # ALCHEMI_CAMPAIGN_ARGS does not fail, and it changes nothing.
            setup_args = []
            if opts.place_site_water:
                setup_args += ["--place-site-water", opts.place_site_water]
            rc = step("09a_setup_pmx_edge.py", common + setup_args, log)
            if rc == 0:
                rc = step("09b_run_pmx_edge.py", common + opts.run_args, log)
            if rc == 0:
                # Diagnostics must not be able to fail the run: they report on
                # a result that already exists.
                step("09e_check_finite_size.py", common, log)
                step("09j_aggregate_replicates.py",
                     ["--edge", edge, "--ff", ff], log)
                # Refresh README.md, STATUS.md and the day's history row, so
                # the status follows the runs without anyone running it. On
                # the clusters this writes nothing (10 says why).
                step("10_status.py", [], log)
    except KeyboardInterrupt:
        # step() has already stopped the process group and waited for it, so
        # by here nothing of this run is still writing and the lock is safe to
        # release. stop_child is called again only to cover an interrupt that
        # arrives between two steps.
        stop_child()
        print(f"  {job['key']}: stopped; it resumes from its checkpoint",
              flush=True)
        # The claim is kept on purpose. This site has the partial run on its
        # disk, so it is the one that should finish it: a requeued job or a
        # restarted worker asks for its own claims first. If it never comes
        # back, 09w finds the job or the process gone and gives the run back.
        raise
    finally:
        drop_lock(edge, ff, rep)

    if claims is not None:
        settle_claim(claims, job["key"], opts.site,
                     finished=(rc == 0 and is_done(edge, ff, rep)))

    mins = (time.time() - t0) / 60
    att = state["attempts"].setdefault(job["key"], {"failures": 0})
    att["last_site"] = opts.site
    att["last_time"] = now()
    if rc == 0 and is_done(edge, ff, rep):
        att["failures"] = 0
        att.pop("last_error", None)
        freed = 0 if opts.keep_raw else tidy(edge, ff, rep)
        save_state(state)
        print(f"  {job['key']}: done in {mins:.0f} min"
              + (f", {human(freed)} of raw data cleared" if freed else ""),
              flush=True)
        return True

    # Exit 3 from 09b means it refused before doing any work -- an unmet
    # precondition such as MPS being down, costing no GPU time. That is the
    # operator's environment to fix, not evidence that the run is bad, so it
    # must not eat a retry. It did once: two edges lost both retries in 12
    # seconds to an MPS daemon that was down, which silently removed them from
    # the queue and left the gate unable to answer its question at all.
    if rc == REFUSED_BEFORE_WORK:
        att["last_error"] = "refused before starting (precondition not met)"
        save_state(state)
        print(f"  {job['key']}: not started — a precondition is not met, so "
              f"this does not count as a failure ({att.get('failures', 0)}/"
              f"{opts.max_failures} still). See {logfile}", flush=True)
        return False

    att["failures"] = att.get("failures", 0) + 1
    att["last_error"] = (f"exit {rc}" if rc else
                         "exited 0 but wrote no edge_summary.json")
    save_state(state)
    print(f"  {job['key']}: FAILED ({att['last_error']}) after {mins:.0f} min "
          f"— failure {att['failures']}/{opts.max_failures}; see {logfile}",
          flush=True)
    return False


# ------------------------------------------------------------------- main ---

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="store_true",
                    help="take runs until the queue is empty, then exit")
    ap.add_argument("--list", action="store_true", help="show the queue")
    ap.add_argument("--status", action="store_true",
                    help="counts, failures and live locks")
    ap.add_argument("--tidy-all", action="store_true",
                    help="clear reproducible bulk from every finished run")
    ap.add_argument("--reset", metavar="KEY",
                    help="clear the failure count for one key, or 'all'")
    ap.add_argument("--ff", choices=FFS, help="restrict to one force field")
    ap.add_argument("--only", metavar="EDGES",
                    help="restrict to these edges: a comma-separated list, or "
                         "a file with one edge_id per line. Use it to put a "
                         "specific set in front of the tier order -- the four "
                         "charge bridges, say, which are the riskiest edges in "
                         "the network and worth seeing early.")
    ap.add_argument("--replicates", default=",".join(str(i) for i in
                                                     range(1, N_REPLICATES + 1)),
                    help="comma-separated replicates to work through, in order")
    ap.add_argument("--limit", type=int, help="stop after this many runs")
    ap.add_argument("--max-failures", type=int, default=2,
                    help="give up on a run after this many failures (default 2)")
    ap.add_argument("--steal-after", type=float, default=36.0, metavar="H",
                    help="treat another host's lock as stale after H hours "
                         "(default 36, above the 24 h SLURM limit)")
    ap.add_argument("--shard", metavar="I/N",
                    help="take only the runs belonging to shard I of N "
                         "(0-based). This is how the desktop and ada are kept "
                         "off each other's work: their filesystems are "
                         "separate, so the directory locks cannot see across "
                         "sites. Ownership is by hash of the run key, so it is "
                         "the same on every machine and across restarts.")
    ap.add_argument("--no-claims", action="store_true",
                    help="do not ask or write the shared record of who has "
                         "taken which run (09v). Only for a run that is not "
                         "part of the shared list, such as a protocol test.")
    ap.add_argument("--ff-major", action="store_true",
                    help="take every run of the first force field before any "
                         "of the second, instead of edge by edge")
    ap.add_argument("--reverse", action="store_true",
                    help="take the heaviest tier first")
    ap.add_argument("--take-for-hours", type=float, metavar="H",
                    help="start no new run once this worker has been going "
                         "for H hours. A run already started is finished.")
    ap.add_argument("--site", default=os.environ.get("ALCHEMI_SITE")
                    or socket.gethostname())
    ap.add_argument("--keep-raw", action="store_true",
                    help="do not delete trajectories after a run finishes")
    ap.add_argument("--dry-run", action="store_true",
                    help="with --tidy-all, report what would be freed")
    ap.add_argument("--place-site-water", default=None, metavar="SITE",
                    help="pass --place-site-water to 09a, putting one water in "
                         "the named conserved site (C1). OFF by default; see "
                         "09t and notes/01_system_and_setup.md. Changes the structure every "
                         "equilibration starts from, so runs made with it are "
                         "a separate measurement, not more replicates.")
    ap.add_argument("--minimise-end-states", action="store_true",
                    help="pass --minimise-end-states to 09a, so state B is "
                         "minimised too and eq1 starts from em1.gro. OFF by "
                         "default; it is under test, not adopted. A run already "
                         "built without it keeps its structures unless rebuilt "
                         "with --force.")
    ap.add_argument("run_args", nargs="*",
                    help="extra arguments passed straight to 09b, after --; "
                         "e.g. -- --ntomp 2 --reserve-cores 4")
    opts = ap.parse_args()

    # A worker is stopped with SIGTERM more often than it ends by itself -- a
    # reboot, a restart to pick up a code change, scancel on a SLURM node.
    # Python does not run `finally` for a default SIGTERM, so without this the
    # lock outlives the worker and --status reports a run as live until the
    # stale check notices the dead pid. Raising KeyboardInterrupt instead lets
    # run_one's finally release the lock, and the exit code still says the run
    # did not finish.
    def _term(signum, frame):
        raise KeyboardInterrupt(f"signal {signum}")
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, _term)

    reps = tuple(int(x) for x in opts.replicates.split(",") if x.strip())
    shard = None
    if opts.shard:
        try:
            i, n = (int(x) for x in opts.shard.split("/"))
        except ValueError:
            raise SystemExit("--shard takes I/N, e.g. 0/3")
        if not 0 <= i < n:
            raise SystemExit(f"--shard {opts.shard}: I must be 0 <= I < N")
        shard = (i, n)
    only, only_order = None, None
    if opts.only:
        f = Path(opts.only)
        items = [tok for line in (f.read_text() if f.exists() else opts.only).splitlines()
                 for tok in line.split("#", 1)[0].replace(",", " ").split()]
        only = set(items)
        if f.exists():
            only_order = {e: idx for idx, e in enumerate(items)}
        known = {r["edge_id"] for r in plan_rows()}
        unknown = only - known
        if unknown:
            raise SystemExit("not in the production plan: "
                             + ", ".join(sorted(unknown)))
    rows = plan_rows()
    state = load_state()

    if opts.reset:
        if opts.reset == "all":
            state["attempts"] = {}
        else:
            state["attempts"].pop(opts.reset, None)
        save_state(state)
        print(f"failure count cleared: {opts.reset}")
        return

    if opts.tidy_all:
        total = 0
        for row in rows:
            for ff in FFS:
                for rep in reps:
                    total += tidy(row["edge_id"], ff, rep, dry=opts.dry_run)
        verb = "would free" if opts.dry_run else "freed"
        print(f"{verb} {human(total)}")
        return

    claims, claimed = None, {}
    if not opts.no_claims:
        claims = CLAIMS.Claims()
        while True:
            try:
                claimed = claims.listing()["claims"]
                break
            except CLAIMS.Unreachable as e:
                if not opts.run:
                    print(f"!! the shared record on /gpfs could not be reached "
                          f"({e}). What follows is this disk's view only: a "
                          f"run shown as queued may be taken or finished "
                          f"elsewhere.\n", flush=True)
                    break
                print(f"the shared record on /gpfs could not be reached ({e}); "
                      f"nothing is started without it. Trying again in 5 "
                      f"minutes.", flush=True)
                time.sleep(300)

    q = queue(rows, state, opts.max_failures, opts.steal_after, opts.ff, reps,
              only, shard, opts.site, claimed, opts.ff_major, opts.reverse,
              only_order)

    # Said once, before any of --status, --list or --run report anything, so
    # that the command used to ask "what would I take" shows it too.
    pool = pool_id()
    warn = split_warning(pool, reps)
    if warn:
        print(f"!! {warn}\n", flush=True)

    if opts.status or (not opts.run and not opts.list):
        scope = [r for r in rows if not only or r["edge_id"] in only]
        ffs = (opts.ff,) if opts.ff else FFS
        done = sum(is_done(r["edge_id"], ff, rep)
                   for r in scope for ff in ffs for rep in reps)
        total = len(scope) * len(ffs) * len(reps)
        held = [(f"{r['edge_id']}:{ff}:r{rep}",
                 read_lock(lock_path(r["edge_id"], ff, rep)))
                for r in scope for ff in ffs for rep in reps
                if lock_state(r["edge_id"], ff, rep, opts.steal_after)[0] == "held"]
        gave_up = {k: v for k, v in state["attempts"].items()
                   if v.get("failures", 0) >= opts.max_failures}
        print(f"site {opts.site}"
              + (f"  shard {shard[0]}/{shard[1]}" if shard else ""))
        print(f"done      {done}/{total}")
        if claims is not None:
            keys = {f"{r['edge_id']}:{ff}:r{rep}"
                    for r in scope for ff in ffs for rep in reps}
            fin = sum(1 for k in keys if claimed.get(k, {}).get("state") == "done")
            away = sorted(k for k in keys
                          if claimed.get(k, {}).get("state") == "held"
                          and claimed[k].get("site") != opts.site)
            print(f"all sites {fin}/{total} finished, {len(away)} taken elsewhere")
            for k in away:
                print(f"    {k}  ({claimed[k].get('site')}, "
                      f"since {claimed[k].get('taken')})")
        print(f"queued    {len(q)}")
        print(f"running   {len(held)}")
        for k, owner in held:
            print(f"    {k}  ({(owner or {}).get('site', '?')}, "
                  f"since {(owner or {}).get('taken', '?')})")
        print(f"given up  {len(gave_up)}")
        for k, v in sorted(gave_up.items()):
            print(f"    {k}  {v.get('failures')}x  {v.get('last_error')}")
        if gave_up:
            print("    clear one with --reset <key> once the cause is fixed")
        return

    if opts.list:
        print(f"{len(q)} run(s) queued; first 20:")
        for j in q[:20]:
            note = f"  [{j['failures']} prior failure(s)]" if j["failures"] else ""
            print(f"    {j['key']:<48} {j['tier']}{note}")
        return

    print(f"campaign on {opts.site} [pool {pool}]"
          + (f" shard {shard[0]}/{shard[1]}" if shard else "")
          + f": {len(q)} run(s) queued", flush=True)
    taken = 0
    started, listed = time.time(), time.time()
    try:
        for job in q:
            if opts.limit and taken >= opts.limit:
                print(f"--limit {opts.limit} reached")
                break
            if (opts.take_for_hours is not None
                    and (time.time() - started) / 3600 >= opts.take_for_hours):
                print(f"--take-for-hours {opts.take_for_hours:g} reached; "
                      f"starting nothing more")
                break
            if is_done(job["edge"], job["ff"], job["replicate"]):
                continue          # finished here while we worked
            if claims is not None:
                # The queue was built when this worker started, which can be
                # days ago. Read the record again, at most every two minutes,
                # so that runs the other sites have taken since are passed
                # over without asking about each one.
                if time.time() - listed > 120:
                    try:
                        claimed = claims.listing()["claims"]
                        listed = time.time()
                    except CLAIMS.Unreachable:
                        pass      # run_one asks again, and waits if it must
                cl = claimed.get(job["key"])
                if cl and (cl.get("state") == "done"
                           or cl.get("site") != opts.site):
                    continue
            if run_one(job, state, opts, claims) is None:
                continue          # not started: somebody else has it
            taken += 1
    except KeyboardInterrupt as e:
        print(f"\ncampaign stopped ({e}) after {taken} run(s); the in-flight "
              f"run resumes from its checkpoint when a worker takes it again",
              flush=True)
        raise SystemExit(130)
    print(f"campaign pass finished: {taken} run(s) attempted", flush=True)


if __name__ == "__main__":
    main()

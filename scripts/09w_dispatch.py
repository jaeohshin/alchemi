#!/usr/bin/env python
"""
09w — Keep all three sites supplied with work, without anyone watching.

Run on the desktop, every 15 minutes, by cron:

    */15 * * * * cd /data/work/alchemi && .local/alchemi_env/bin/python \\
                 scripts/09w_dispatch.py >> logs/dispatch.log 2>&1

    scripts/09w_dispatch.py --dry-run     # say what it would do, do nothing
    scripts/09w_dispatch.py --no-push     # everything except the daily push

One pass does these things, in this order, and then exits:

  1. reads the shared record of who has taken which run (09v, on /gpfs) and
     the queue of each cluster;
  2. records runs that finished but were not recorded -- a worker killed
     between writing its result and saying so;
  3. gives back runs whose holder is gone: a SLURM job that is no longer in
     the queue AND that sacct says has ended, or a desktop process that has
     died. Both conditions, because giving back a run somebody is still
     working on is the one mistake here that costs a duplicate;
  4. starts the desktop worker if none is running;
  5. submits jobs to each cluster, up to the numbers in configs/dispatch.json.
     A job is not given a run. It takes the first free one when it starts
     (09h's `next` mode), so a job that waits three days in ada's queue holds
     nothing while it waits;
  6. brings finished cluster results to the desktop (09q) and refreshes the
     status (10);
  7. at each hour listed in configs/dispatch.json's push_hours, commits the
     status files and pushes them to GitHub and to /gpfs.

WHAT IT WILL NOT DO
  - submit anywhere it cannot read the queue, or do anything at all when it
    cannot read the shared record. Not knowing is not the same as free.
  - submit to a site whose last few runs all failed (stop_after_failures).
    It says so in the status and waits for a person.
  - stop a running worker or cancel a job. It only ever starts things.
  - add replicates. The list is the replicates named in the config, and when
    every run in it is finished or taken, nothing more is submitted.

It keeps no memory of its own between passes. What is finished is the result
files and the shared record; what is running is the queues and the process
table. A pass that is killed half way is repaired by the next one.
"""
from __future__ import annotations

import argparse
import csv
import fcntl
import importlib.util
import json
import os
import re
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
STATUS_DIR = ROOT / "outputs" / "status"
SNAPSHOT = STATUS_DIR / "dispatch.json"
ACTIONS = STATUS_DIR / "dispatch_log.csv"
PUSH_MARK = STATUS_DIR / "last_push.txt"
LOCK = ROOT / "logs" / "dispatch.lock"
PY = sys.executable
FFS = ("gaff2", "openff230")
JOB_NAME = "rbfe-next"
MAX_FAILURES = 2          # 09g's default: a filesystem gives up on a run after this

ALIVE = {"RUNNING", "PENDING", "REQUEUED", "REQUEUE_HOLD", "REQUEUE_FED",
         "RESIZING", "SUSPENDED", "COMPLETING", "CONFIGURING", "STAGE_OUT",
         "SIGNALING", "STOPPED"}


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


CLAIMS = _load("claims09v", SCRIPTS / "09v_claims.py")


def stamp() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def say(msg: str) -> None:
    print(f"{stamp()}  {msg}", flush=True)


def read_json(p: Path) -> dict:
    try:
        return json.loads(p.read_text())
    except (OSError, json.JSONDecodeError):
        return {}


def record(action: str, site: str, detail: str, dry: bool) -> None:
    """One line per thing done, so the holiday can be read back afterwards."""
    say(f"{'WOULD ' if dry else ''}{action} [{site}] {detail}")
    if dry:
        return
    STATUS_DIR.mkdir(parents=True, exist_ok=True)
    new = not ACTIONS.exists()
    with ACTIONS.open("a", newline="") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(["time", "action", "site", "detail"])
        w.writerow([stamp(), action, site, detail])


def ssh(host: str, remote: str, timeout: int = 60) -> tuple[int, str]:
    try:
        r = subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15",
                            host, remote],
                           capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.SubprocessError) as e:
        return 255, str(e)
    return r.returncode, (r.stdout if r.returncode == 0 else r.stdout + r.stderr)


# ---------------------------------------------------------------- the list ---

def read_only_edges(cfg: dict) -> tuple[str | None, list[str] | None]:
    """Optional subset of edges named in configs/dispatch.json ('only_edges')."""
    spec = cfg.get("only_edges")
    if not spec:
        return None, None
    with PLAN.open() as fh:
        known = {r["edge_id"] for r in csv.DictReader(fh)}
    if isinstance(spec, str):
        if not re.match(r"^[A-Za-z0-9_./-]+$", spec) or ".." in spec:
            raise SystemExit(f"configs/dispatch.json: refusing only_edges path {spec!r}")
        p = ROOT / spec
        if not p.is_file():
            raise SystemExit(f"configs/dispatch.json: only_edges file not found: {spec}")
        items = [tok for line in p.read_text().splitlines()
                 for tok in line.split("#", 1)[0].replace(",", " ").split()]
        rel = spec
    elif isinstance(spec, list):
        items = [str(x).strip() for x in spec if str(x).strip()]
        rel = None
    else:
        raise SystemExit("configs/dispatch.json: only_edges must be a path or list")
    seen, ordered = set(), []
    for e in items:
        if e not in known:
            raise SystemExit(f"configs/dispatch.json: unknown edge in only_edges: {e!r}")
        if e not in seen:
            seen.add(e)
            ordered.append(e)
    if not ordered:
        raise SystemExit("configs/dispatch.json: only_edges is empty")
    return rel, ordered


def planned_keys(reps: list[int], only_edges: list[str] | None = None) -> list[str]:
    if only_edges is not None:
        edges = list(only_edges)
    else:
        with PLAN.open() as fh:
            edges = [r["edge_id"] for r in csv.DictReader(fh)]
    return [f"{e}:{ff}:r{rep}" for rep in reps for ff in FFS for e in edges]


def finished_here(keys: list[str]) -> set[str]:
    """Runs on this disk that are finished under the current settings.

    A result made under earlier settings is not a finished run of this list,
    however complete it looks: 09j's off_plan is the test, the same one the
    status and the aggregate use.
    """
    j = _load("agg09j", SCRIPTS / "09j_aggregate_replicates.py")
    out = set()
    for k in keys:
        edge, ff, rep = k.split(":")
        s = read_json(RUN_ROOT / edge / ff / rep / "edge_summary.json")
        if s and not j.off_plan(edge, s):
            out.add(k)
    return out


# ------------------------------------------------------------- the queues ---

def queue_of(host: str, gpfs_root: str) -> list[dict] | None:
    """Every job the user has on one cluster, or None if it cannot be asked."""
    rc, out = ssh(host, "squeue -h -r -u $(id -un) -o '%A|%j|%T|%r|%Z'")
    if rc != 0:
        return None
    jobs = []
    for line in out.splitlines():
        p = line.strip().split("|")
        if len(p) != 5:
            continue
        jobs.append({"id": p[0], "name": p[1], "state": p[2], "reason": p[3],
                     "ours": p[4].rstrip("/") == gpfs_root.rstrip("/")})
    return jobs


def job_ended(host: str, jid: str) -> bool:
    """Does the scheduler's own accounting say this job is over? False if unsure."""
    rc, out = ssh(host, f"sacct -n -X -j {int(jid)} -o State")
    if rc != 0:
        return False
    states = [l.split()[0].rstrip("+") for l in out.splitlines() if l.strip()]
    return bool(states) and not any(s in ALIVE for s in states)


# ---------------------------------------------------------------- desktop ---

def desktop_workers() -> list[int]:
    """Pids of 09g workers running on this machine."""
    me, pids = os.getuid(), []
    for d in Path("/proc").iterdir():
        if not d.name.isdigit():
            continue
        try:
            if d.stat().st_uid != me:
                continue
            cmd = (d / "cmdline").read_bytes().split(b"\0")
        except OSError:
            continue
        if any(c.endswith(b"09g_campaign.py") for c in cmd) and b"--run" in cmd:
            pids.append(int(d.name))
    return pids


def start_desktop_worker(site_cfg: dict, reps: list[int],
                         only_rel: str | None = None) -> int:
    args = (["--run", "--replicates", ",".join(str(r) for r in reps)]
            + (["--only", only_rel] if only_rel else [])
            + list(site_cfg.get("worker_args", []))
            + ["--"] + list(site_cfg.get("run_args", [])))
    for a in args:
        if not re.match(r"^[A-Za-z0-9_.,=/-]+$", a):
            raise SystemExit(f"configs/dispatch.json: refusing worker argument {a!r}")
    script = ("set +u; ALCHEMI_QUIET=1 source scripts/00f_env.sh; "
              "source scripts/00d_mps.sh start; "
              'exec nice -n 6 "${ALCHEMI_ENV}/bin/python" -u '
              "scripts/09g_campaign.py " + " ".join(args))
    log = (ROOT / "logs" / "desktop_worker.log").open("a")
    log.write(f"\n=== worker started by 09w {stamp()}\n")
    log.flush()
    p = subprocess.Popen(["bash", "-c", script], cwd=ROOT, stdout=log,
                         stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                         start_new_session=True)
    return p.pid


# ------------------------------------------------------------ the failures ---

def paused_by_failures(attempts: dict, site: str, n: int) -> str | None:
    """A sentence if the last n runs this site attempted all failed, else None.

    09g clears last_error when a run succeeds, so a record that still carries
    one is a run whose most recent attempt did not finish.
    """
    mine = [(v.get("last_time", ""), k, v) for k, v in attempts.items()
            if re.sub(r"-\d+$", "", str(v.get("last_site", ""))) == site]
    mine.sort(reverse=True)
    last = mine[:n]
    if len(last) < n or not all(v.get("last_error") for _, _, v in last):
        return None
    return ("the last " + str(n) + " runs attempted on " + site + " all failed: "
            + "; ".join(f"{k} ({v.get('last_error')})" for _, k, v in last))


# ------------------------------------------------------------------- push ---

def due_slot(hours: list[int], now: datetime | None = None) -> str | None:
    """The push slot that is due, as "YYYY-MM-DD HH", or None before the first.

    One slot per hour in `hours`: the latest one already reached today. A pass
    at 17:03 with hours [5, 17] gets the 17 slot; one at 16:50 gets the 5
    slot, which has been pushed already, so nothing happens. A machine that
    was off all morning pushes once when it comes back, for the last slot it
    missed, not once for each.
    """
    now = now or datetime.now()
    past = [h for h in sorted(set(hours)) if now.hour >= h]
    return f"{now:%Y-%m-%d} {past[-1]:02d}" if past else None


def daily_push(hours: list[int], dry: bool) -> None:
    slot = due_slot(hours)
    if slot is None:
        return
    today = slot[:10]
    try:
        # A mark of just the date is from when the push ran once a day, at
        # what is now the first hour in the list; read it as that slot.
        mark = PUSH_MARK.read_text().strip()
        if len(mark) == 10:
            mark = f"{mark} {min(hours):02d}"
        if mark == slot:
            return
    except OSError:
        pass
    paths = ["README.md", "STATUS.md", "outputs/status/history.csv"]

    def git(*a: str, timeout: int = 120) -> tuple[int, str]:
        r = subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True,
                           timeout=timeout)
        return r.returncode, (r.stdout + r.stderr).strip()

    rc, branch = git("rev-parse", "--abbrev-ref", "HEAD")
    if rc != 0 or branch != "main":
        say(f"status push skipped: on branch {branch!r}, not main")
        return
    if dry:
        record("push", "desktop", f"status of {slot}", dry)
        return
    git("add", "--", *paths)
    rc, _ = git("diff", "--cached", "--quiet", "--", *paths)
    if rc != 0:
        # Only these three files, whatever else happens to be staged.
        rc, out = git("commit", "-q", "-m", f"Status {slot}:00 (automatic)", "--", *paths)
        if rc != 0:
            say(f"daily push: commit failed: {out[-300:]}")
            return
    rc, out = git("push", "-q", "origin", "main", timeout=180)
    if rc != 0:
        say(f"daily push: GitHub refused or could not be reached: {out[-300:]}")
        return
    r = subprocess.run(["bash", "scripts/09i_sync_ada.sh", "push"], cwd=ROOT,
                       capture_output=True, text=True, timeout=300)
    PUSH_MARK.write_text(slot + "\n")
    record("push", "desktop", f"status of {slot} to GitHub"
           + (" and /gpfs" if r.returncode == 0 else "; /gpfs push FAILED"), dry)


# ------------------------------------------------------------------- main ---

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dry-run", action="store_true",
                    help="read everything, change nothing, say what would be done")
    ap.add_argument("--no-push", action="store_true",
                    help="skip the scheduled commit and push of the status")
    opts = ap.parse_args()
    dry = opts.dry_run

    if str(ROOT).startswith("/gpfs/"):
        raise SystemExit("09w runs on the desktop: it is the one site that can "
                         "ask both clusters and see the desktop's processes.")

    LOCK.parent.mkdir(parents=True, exist_ok=True)
    lock = LOCK.open("w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        say("another pass is still running; this one does nothing")
        return 0

    cfg = read_json(ROOT / "configs" / "dispatch.json")
    hosts = read_json(ROOT / "configs" / "status.json").get("hosts", {})
    if not cfg or not hosts:
        raise SystemExit("configs/dispatch.json or configs/status.json is unreadable")
    reps = [int(r) for r in cfg["replicates"]]
    only_rel, only_edges = read_only_edges(cfg)
    if only_edges is not None and only_rel is None:
        raise SystemExit("configs/dispatch.json: pass only_edges as a file path under configs/")
    gpfs_root = cfg["gpfs_root"]
    sites = cfg["sites"]
    n_fail = int(cfg.get("stop_after_failures", 3))
    keys = planned_keys(reps, only_edges)
    this_host = socket.gethostname()

    # 1. the shared record ---------------------------------------------------
    claims = CLAIMS.Claims()
    try:
        rec = claims.listing(with_state=True)
    except CLAIMS.Unreachable as e:
        say(f"the shared record on /gpfs could not be reached ({e}). Nothing "
            f"is started or submitted without it.")
        return 1
    claimed: dict = rec["claims"]
    gpfs_attempts: dict = rec.get("attempts", {})
    gpfs_finished = set(rec.get("finished_here", []))

    queues = {name: queue_of(hosts[name], gpfs_root)
              for name in sites if name != "desktop" and name in hosts}
    for name, q in queues.items():
        if q is None:
            say(f"{name}: the queue could not be read; nothing is submitted or "
                f"given back there in this pass")

    # 2. finished but not recorded -------------------------------------------
    here = finished_here(keys)
    for k in sorted(here):
        if claimed.get(k, {}).get("state") != "done":
            record("record-finished", "desktop", k, dry)
            if not dry:
                claims.done(k, "desktop")
            claimed[k] = {"state": "done", "site": "desktop"}
    for k, c in sorted(claimed.items()):
        # Only a run that a job of the present scheme had taken. A result that
        # sits on /gpfs with no claim on it was made before this scheme, under
        # settings nobody has checked here, and is not to be called finished.
        site = re.sub(r"-\d+$", "", str(c.get("site", "")))
        if c["state"] == "held" and site in queues and k in gpfs_finished:
            record("record-finished", site, k, dry)
            if not dry:
                claims.done(k, str(c["site"]))
            claimed[k] = {"state": "done", "site": c["site"]}

    # 3. holders that are gone -----------------------------------------------
    workers = desktop_workers()
    d_cfg = sites.get("desktop", {})
    local_attempts = read_json(RUN_ROOT / "campaign_state.json").get("attempts", {})
    pause = {"desktop": paused_by_failures(local_attempts, "desktop", n_fail)}
    for name in queues:
        pause[name] = paused_by_failures(gpfs_attempts, name, n_fail)

    def pid_is_worker(pid) -> bool:
        return isinstance(pid, int) and pid in workers

    live_desktop_claim = any(
        c["state"] == "held" and c.get("site") == "desktop"
        and c.get("host") == this_host and pid_is_worker(c.get("pid"))
        for c in claimed.values())
    for k, c in sorted(claimed.items()):
        if c["state"] != "held":
            continue
        site = str(c.get("site", ""))
        m = re.match(r"^([A-Za-z]+)-(\d+)$", site)
        gone = None
        if m and m.group(1) in queues:
            name, jid = m.group(1), m.group(2)
            q = queues[name]
            if (q is not None and jid not in {j["id"] for j in q}
                    and (c.get("age_min") or 0) > 10
                    and job_ended(hosts[name], jid)):
                gone = f"job {jid} is not in {name}'s queue and sacct says it ended"
        elif site == "desktop" and c.get("host") == this_host:
            if not pid_is_worker(c.get("pid")):
                # A worker that restarts asks for its own runs first, so a
                # dead holder is left alone while a restart can still come.
                # It is given back when no restart will come (the desktop is
                # switched off in the config, or stopped by failures), or when
                # a live worker has already moved on to something else.
                if live_desktop_claim:
                    gone = "its process has died and the worker has moved on"
                elif not workers and (not d_cfg.get("enabled") or pause["desktop"]):
                    gone = "its process has died and the desktop is not taking work"
        if gone:
            record("give-back", re.sub(r"-\d+$", "", site), f"{k}: {gone}", dry)
            if not dry:
                claims.release(k, site, force=True)
            del claimed[k]

    # what is left to take ---------------------------------------------------
    free = [k for k in keys if k not in claimed]
    gave_up_gpfs = {k for k, v in gpfs_attempts.items()
                    if v.get("failures", 0) >= MAX_FAILURES}
    gave_up_here = {k for k, v in local_attempts.items()
                    if v.get("failures", 0) >= MAX_FAILURES}
    free_gpfs = [k for k in free if k not in gave_up_gpfs]
    free_here = [k for k in free if k not in gave_up_here]
    mine_waiting = [k for k, c in claimed.items()
                    if c["state"] == "held" and c.get("site") == "desktop"]

    snap = {"time": stamp(), "replicates": reps,
            "only_edges": only_rel,
            "n_edges": len(only_edges) if only_edges is not None else None,
            "planned": len(keys),
            "finished": sum(1 for k in keys if claimed.get(k, {}).get("state") == "done"),
            "taken": sum(1 for k in keys if claimed.get(k, {}).get("state") == "held"),
            "free": len(free), "finished_by": {}, "sites": {}}
    for k in keys:
        c = claimed.get(k)
        if c and c["state"] == "done":
            s = re.sub(r"-\d+$", "", str(c.get("site")))
            snap["finished_by"][s] = snap["finished_by"].get(s, 0) + 1

    # 4. the desktop worker --------------------------------------------------
    d = {"enabled": bool(d_cfg.get("enabled")), "workers": len(workers),
         "stopped_because": pause["desktop"]}
    if d_cfg.get("enabled") and not workers:
        if pause["desktop"]:
            say(f"desktop: not started — {pause['desktop']}")
        elif free_here or mine_waiting:
            record("start-worker", "desktop",
                   f"{len(free_here)} free run(s), {len(mine_waiting)} to resume", dry)
            if not dry:
                start_desktop_worker(d_cfg, reps, only_rel)
            d["workers"] = 1
    snap["sites"]["desktop"] = d

    # 5. the clusters --------------------------------------------------------
    # Runs promised to jobs that are waiting: each will take one when it
    # starts, so they are not free to promise again.
    promised = 0
    for name, q in queues.items():
        if q is not None:
            promised += sum(1 for j in q if j["ours"] and j["state"] == "PENDING")
    for name, q in queues.items():
        s_cfg = sites[name]
        info = {"enabled": bool(s_cfg.get("enabled")), "stopped_because": pause[name]}
        if q is None:
            info["queue"] = "no answer"
            snap["sites"][name] = info
            continue
        ours = [j for j in q if j["ours"]]
        info.update(running=sum(1 for j in ours if j["state"] == "RUNNING"),
                    waiting=sum(1 for j in ours if j["state"] == "PENDING"),
                    all_my_jobs=len(q))
        counted = len(q) if s_cfg.get("count") == "all my jobs" else len(ours)
        room = int(s_cfg["max_jobs"]) - counted
        if "max_all_my_jobs" in s_cfg:
            active_all = sum(
                1 for j in q
                if j["ours"] or j["state"] != "PENDING"
                or not j["reason"].startswith(("JobHeld", "JobArrayTaskLimit",
                                               "Dependency", "BeginTime"))
            )
            other_waiting_gpu = any(
                not j["ours"] and j["state"] == "PENDING"
                and any(r in j["reason"] for r in ("Resources", "Priority",
                                                   "QOSGrp", "QOSMax"))
                for j in q
            )
            room = 0 if other_waiting_gpu else min(
                room, int(s_cfg["max_all_my_jobs"]) - active_all
            )
        want = max(0, min(room, len(free_gpfs) - promised))
        info["room"] = max(room, 0)
        if not s_cfg.get("enabled"):
            want = 0
        elif pause[name]:
            say(f"{name}: nothing submitted — {pause[name]}")
            want = 0
        sbatch_args = list(s_cfg.get("sbatch", []))
        for a in sbatch_args:
            if not re.match(r"^--[A-Za-z0-9_.,:=-]+$", a):
                raise SystemExit(f"configs/dispatch.json: refusing sbatch argument {a!r}")
        submitted = []
        for _ in range(want):
            only_tail = f" {only_rel}" if only_rel else ""
            cmd = (f"cd {gpfs_root} && mkdir -p logs && sbatch --parsable "
                   f"--job-name={JOB_NAME} --output=logs/rbfe_%j.out "
                   f"--error=logs/rbfe_%j.out {' '.join(sbatch_args)} "
                   f"scripts/09h_ada_edge.sbatch next "
                   f"{','.join(str(r) for r in reps)} "
                   f"{float(s_cfg.get('take_hours', 12)):g}{only_tail}")
            if dry:
                record("submit", name, "one job", dry)
                submitted.append("dry")
                continue
            rc, out = ssh(hosts[name], cmd)
            jid = out.strip().split(";")[0]
            if rc != 0 or not jid.isdigit():
                say(f"{name}: sbatch failed: {out.strip()[-300:]}")
                break
            record("submit", name, f"job {jid}", dry)
            submitted.append(jid)
        promised += len(submitted)
        info["submitted_now"] = len(submitted)
        snap["sites"][name] = info

    # 6. results home, status ------------------------------------------------
    away = [k for k, c in claimed.items() if c["state"] == "done"
            and re.sub(r"-\d+$", "", str(c.get("site"))) in queues
            and not (RUN_ROOT / k.split(":")[0] / k.split(":")[1] / k.split(":")[2]
                     / "edge_summary.json").exists()]
    if away:
        record("collect", "desktop", f"{len(away)} finished cluster run(s)", dry)
        if not dry:
            r = subprocess.run([PY, str(SCRIPTS / "09q_collect.py"), "--apply"],
                               cwd=ROOT, capture_output=True, text=True, timeout=1800)
            if r.returncode != 0:
                say("collect: 09q said:\n" + (r.stdout + r.stderr)[-1500:])
            for edge, ff in sorted({tuple(k.split(":")[:2]) for k in away}):
                subprocess.run([PY, str(SCRIPTS / "09j_aggregate_replicates.py"),
                                "--edge", edge, "--ff", ff], cwd=ROOT,
                               capture_output=True, text=True, timeout=600)
    if not dry:
        STATUS_DIR.mkdir(parents=True, exist_ok=True)
        tmp = SNAPSHOT.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(snap, indent=2) + "\n")
        tmp.replace(SNAPSHOT)
        subprocess.run([PY, str(SCRIPTS / "10_status.py")], cwd=ROOT,
                       capture_output=True, text=True, timeout=900)

    say(f"{snap['finished']}/{snap['planned']} finished, {snap['taken']} taken, "
        f"{snap['free']} free | "
        + " | ".join(f"{n}: " + (", ".join(f"{k} {v}" for k, v in i.items()
                                           if k in ("workers", "running", "waiting",
                                                    "all_my_jobs", "submitted_now")
                                           ) or "—")
                     for n, i in snap["sites"].items()))

    # 7. the status, to GitHub and /gpfs ---------------------------------------
    if not opts.no_push:
        hours = cfg.get("push_hours") or [cfg.get("daily_push_hour", 5)]
        daily_push([int(h) % 24 for h in hours], dry)
    return 0


if __name__ == "__main__":
    sys.exit(main())

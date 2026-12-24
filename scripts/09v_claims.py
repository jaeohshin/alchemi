#!/usr/bin/env python3
"""
09v — The one record of who has taken which run, read by all three sites.

The desktop writes its runs to /data and the two clusters write theirs to
/gpfs. 09g's lock is a directory inside the run's own directory, so it keeps
two workers on the same filesystem apart and nothing else: the desktop cannot
see a cluster's lock and a cluster cannot see the desktop's. That was handled
by dividing the work by hand before anything started (replicate 1 here,
replicates 2 and 3 there). It stops working the moment the three sites are to
share one list and take from it as GPUs come free, which is what was decided
on 2026-12-24.

So there is one record, in one place every site can reach:

    /gpfs/jaeohshin/work/alchemi/outputs/claims/<edge>--<ff>--r<n>/
        owner.json    who took it: site, host, pid, when
        done.json     written when the run finished, and never removed

ada and syntax mount /gpfs, so for them this is an ordinary directory. The
desktop does not, so it asks over ssh -- the same command, run on a login
node. Taking a run is `mkdir`, which either creates the directory or fails
because somebody else already did, on gpfs as on any other filesystem; two
sites asking at the same instant cannot both be told yes.

    09v_claims.py take    A_001__A_017:gaff2:r1 --site desktop
    09v_claims.py done    A_001__A_017:gaff2:r1 --site desktop
    09v_claims.py release A_001__A_017:gaff2:r1 --site desktop
    09v_claims.py list                    # every claim, as JSON
    09v_claims.py list --text             # the same, to read

Exit codes: 0 done as asked, 10 refused (somebody else holds it, or it is
finished), anything else is an error. A caller that cannot reach the record
must not start the run: not knowing is not the same as free.

WHAT DOES NOT HAPPEN HERE. Nothing in this file decides that a claim is
dead. A claim whose SLURM job has gone, or whose desktop process has died, is
released by 09w_dispatch.py, which is the one program that can ask both
schedulers and look at the desktop's processes. Until it does, the run stays
taken, and the cost of that is a run that waits -- never a run made twice.

Standard library only, on purpose: on a login node this is run by the system
python3, without the project environment.
"""
from __future__ import annotations

import argparse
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
GPFS_ROOT = Path("/gpfs/jaeohshin/work/alchemi")
KEY_RE = re.compile(r"^[A-Za-z0-9_]+:[A-Za-z0-9_]+:r[0-9]+$")
SITE_RE = re.compile(r"^[A-Za-z0-9_.-]+$")

TAKEN, REFUSED = 0, 10


class Unreachable(RuntimeError):
    """The record could not be read or written. Not the same as 'free'."""


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def claims_root(root: Path = ROOT) -> Path:
    return root / "outputs" / "claims"


def key_of(edge: str, ff: str, rep: int) -> str:
    return f"{edge}:{ff}:r{rep}"


def key_dir(key: str, root: Path = ROOT) -> Path:
    if not KEY_RE.match(key):
        raise SystemExit(f"not a run key: {key!r} (want <edge>:<ff>:r<n>)")
    return claims_root(root) / key.replace(":", "--")


def _read(p: Path) -> dict | None:
    try:
        return json.loads(p.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def _write(p: Path, rec: dict) -> None:
    tmp = p.with_name(p.name + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(rec, indent=2) + "\n")
    tmp.replace(p)


# --------------------------------------------------- on the filesystem ---

def take(key: str, site: str, host: str, pid: int, root: Path = ROOT) -> tuple[bool, dict]:
    """Take a run. (True, record) if it is now ours, (False, who has it) if not.

    The same site asking again gets it back: that is a SLURM job that was
    requeued, or a desktop worker restarted, returning to the run it left.
    """
    d = key_dir(key, root)
    d.parent.mkdir(parents=True, exist_ok=True)
    rec = {"key": key, "site": site, "host": host, "pid": pid, "taken": now()}
    try:
        d.mkdir()
    except FileExistsError:
        done = _read(d / "done.json")
        if done is not None:
            return False, {"state": "done", **done}
        owner = _read(d / "owner.json")
        if owner is not None and owner.get("site") == site:
            rec["first_taken"] = owner.get("first_taken", owner.get("taken"))
            _write(d / "owner.json", rec)
            return True, {"state": "held", **rec}
        return False, {"state": "held", **(owner or {"site": "unreadable"})}
    _write(d / "owner.json", rec)
    return True, {"state": "held", **rec}


def done(key: str, site: str, root: Path = ROOT, note: str | None = None) -> dict:
    """Record that the run is finished. Kept for good; the first record stands."""
    d = key_dir(key, root)
    d.mkdir(parents=True, exist_ok=True)
    old = _read(d / "done.json")
    if old is not None:
        return {"state": "done", **old}
    rec = {"key": key, "site": site, "finished": now()}
    if note:
        rec["note"] = note
    _write(d / "done.json", rec)
    return {"state": "done", **rec}


def release(key: str, site: str, root: Path = ROOT, force: bool = False) -> tuple[bool, dict]:
    """Give a run back. Only its holder may, unless forced; never a finished one."""
    d = key_dir(key, root)
    if not d.exists():
        return True, {"state": "free"}
    fin = _read(d / "done.json")
    if fin is not None:
        return False, {"state": "done", **fin}
    owner = _read(d / "owner.json")
    if owner is not None and owner.get("site") != site and not force:
        return False, {"state": "held", **owner}
    for f in d.glob("*"):
        try:
            f.unlink()
        except OSError:
            pass
    try:
        d.rmdir()
    except OSError:
        return False, {"state": "held", **(owner or {"site": "unreadable"})}
    return True, {"state": "free"}


def listing(root: Path = ROOT, with_state: bool = False) -> dict:
    """Every claim. With with_state, also this filesystem's failure counts."""
    out: dict = {"claims": {}, "read": now(), "host": socket.gethostname()}
    base = claims_root(root)
    if base.is_dir():
        for d in sorted(base.iterdir()):
            if not d.is_dir():
                continue
            key = d.name.replace("--", ":")
            fin = _read(d / "done.json")
            if fin is not None:
                out["claims"][key] = {"state": "done", "site": fin.get("site"),
                                      "finished": fin.get("finished")}
                continue
            owner = _read(d / "owner.json") or {"site": "unreadable"}
            try:
                age = (time.time() - d.stat().st_mtime) / 60
            except OSError:
                age = None
            out["claims"][key] = {"state": "held", "site": owner.get("site"),
                                  "host": owner.get("host"), "pid": owner.get("pid"),
                                  "taken": owner.get("taken"),
                                  "age_min": None if age is None else round(age, 1)}
    if with_state:
        st = _read(root / "outputs" / "pmx_runs" / "campaign_state.json") or {}
        out["attempts"] = st.get("attempts", {})
        # Runs this filesystem has finished whether or not anything recorded
        # it: a job killed between writing its result and recording it leaves
        # the result and no record.
        fin = []
        runs = root / "outputs" / "pmx_runs"
        if runs.is_dir():
            for s in runs.glob("*/*/r*/edge_summary.json"):
                edge, ff, rep = s.parts[-4], s.parts[-3], s.parts[-2]
                fin.append(f"{edge}:{ff}:{rep}")
        out["finished_here"] = sorted(fin)
    return out


# ------------------------------------------------- from anywhere at all ---

class Claims:
    """The record, reached directly where /gpfs is mounted and by ssh where not.

    Every method raises Unreachable when it could not get an answer. Callers
    treat that as "do not start": a site that cannot ask must wait.
    """

    def __init__(self, hosts: list[str] | None = None, timeout: int = 45):
        self.local = str(ROOT).startswith("/gpfs/")
        self.hosts = hosts if hosts is not None else default_hosts()
        self.timeout = timeout

    def _remote(self, args: list[str]) -> tuple[int, dict]:
        for a in args:
            if not re.match(r"^[A-Za-z0-9_.:=-]+$", a):
                raise SystemExit(f"refusing to send {a!r} to a remote shell")
        script = f"{GPFS_ROOT}/scripts/09v_claims.py"
        last = "no host configured"
        for host in self.hosts:
            cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", host,
                   "python3", script] + args
            try:
                r = subprocess.run(cmd, capture_output=True, text=True,
                                   timeout=self.timeout)
            except (OSError, subprocess.SubprocessError) as e:
                last = f"{host}: {e}"
                continue
            if r.returncode in (TAKEN, REFUSED):
                try:
                    return r.returncode, json.loads(r.stdout)
                except json.JSONDecodeError:
                    last = f"{host}: answer was not JSON: {r.stdout[:200]!r}"
                    continue
            last = f"{host}: exit {r.returncode}: {(r.stderr or r.stdout)[-300:]!r}"
        raise Unreachable(last)

    def take(self, key: str, site: str) -> tuple[bool, dict]:
        if self.local:
            return take(key, site, socket.gethostname(), os.getpid())
        rc, rec = self._remote(["take", key, "--site", site,
                                "--host", socket.gethostname(),
                                "--pid", str(os.getpid())])
        return rc == TAKEN, rec

    def done(self, key: str, site: str) -> dict:
        if self.local:
            return done(key, site)
        return self._remote(["done", key, "--site", site])[1]

    def release(self, key: str, site: str, force: bool = False) -> tuple[bool, dict]:
        if self.local:
            return release(key, site, force=force)
        rc, rec = self._remote(["release", key, "--site", site]
                               + (["--force"] if force else []))
        return rc == TAKEN, rec

    def listing(self, with_state: bool = False) -> dict:
        if self.local:
            return listing(with_state=with_state)
        return self._remote(["list"] + (["--with-state"] if with_state else []))[1]


def default_hosts() -> list[str]:
    """The ssh aliases of the two clusters, from configs/status.json."""
    cfg = _read(ROOT / "configs" / "status.json") or {}
    return list((cfg.get("hosts") or {}).values())


# ------------------------------------------------------------------ main ---

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("take", "done", "release"):
        p = sub.add_parser(name)
        p.add_argument("key")
        p.add_argument("--site", required=True)
        if name == "take":
            p.add_argument("--host", default=socket.gethostname())
            p.add_argument("--pid", type=int, default=os.getppid())
        if name == "release":
            p.add_argument("--force", action="store_true",
                           help="release whoever holds it (09w, for a claim "
                                "whose job or process is gone)")
        if name == "done":
            p.add_argument("--note")
    p = sub.add_parser("list")
    p.add_argument("--with-state", action="store_true")
    p.add_argument("--text", action="store_true")
    a = ap.parse_args()

    if not str(ROOT).startswith("/gpfs/"):
        # On the desktop the record is not on this disk. Go and ask.
        c = Claims()
        try:
            if a.cmd == "take":
                ok, rec = c.take(a.key, a.site)
            elif a.cmd == "done":
                ok, rec = True, c.done(a.key, a.site)
            elif a.cmd == "release":
                ok, rec = c.release(a.key, a.site, force=a.force)
            else:
                ok, rec = True, c.listing(with_state=a.with_state)
        except Unreachable as e:
            print(f"the record on /gpfs could not be reached: {e}", file=sys.stderr)
            raise SystemExit(2)
    else:
        if getattr(a, "site", None) and not SITE_RE.match(a.site):
            raise SystemExit(f"bad site name {a.site!r}")
        if a.cmd == "take":
            ok, rec = take(a.key, a.site, a.host, a.pid)
        elif a.cmd == "done":
            ok, rec = True, done(a.key, a.site, note=a.note)
        elif a.cmd == "release":
            ok, rec = release(a.key, a.site, force=a.force)
        else:
            ok, rec = True, listing(with_state=a.with_state)

    if a.cmd == "list" and a.text:
        cl = rec["claims"]
        held = {k: v for k, v in cl.items() if v["state"] == "held"}
        print(f"{len(cl)} claim(s): {len(cl) - len(held)} finished, {len(held)} taken")
        for k, v in sorted(held.items()):
            print(f"  taken     {k:<44} {v.get('site')}  since {v.get('taken')}")
        by: dict[str, int] = {}
        for v in cl.values():
            if v["state"] == "done":
                s = re.sub(r"-\d+$", "", v.get("site") or "?")
                by[s] = by.get(s, 0) + 1
        for s, n in sorted(by.items()):
            print(f"  finished  {n:>4} by {s}")
    else:
        print(json.dumps(rec))
    raise SystemExit(TAKEN if ok else REFUSED)


if __name__ == "__main__":
    main()

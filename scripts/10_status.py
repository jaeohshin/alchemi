#!/usr/bin/env python
"""
10 — Regenerate the project status from what is actually on disk.

Progress is never typed by hand. Every number is read from a real artifact --
the plan, the work split, an edge_summary.json, the work values -- so the
status cannot drift from the runs.

    .local/alchemi_env/bin/python scripts/10_status.py            # write
    .local/alchemi_env/bin/python scripts/10_status.py --show     # print only
    .local/alchemi_env/bin/python scripts/10_status.py --no-queue # skip ssh

It writes three things, on the desktop only (the analysis site):

    README.md                   the short block between the STATUS markers
    STATUS.md                   the per-edge tables
    outputs/status/history.csv  one row per day, so the pace can be seen

WHAT IS COUNTED (rewritten 2026-12-24). Only runs made under the settings the
plan has NOW count as production: the planned replicate numbers
(configs/work_split.json), and no departure from the plan as
09j_aggregate_replicates.off_plan judges it. The version before this one had
"3 replicates", "3 RTX 4090s" and "648 runs" typed into it, counted protocol
tests as replicates, and pooled a water-placement test into its edge's mean
because nothing on disk told the two apart. Runs made under earlier settings
stay on disk and are listed, uncounted, at the bottom of STATUS.md.

WHAT IS JUDGED. For each edge and force field with a counted result, by the
rules of notes/05_decisions_and_automation.md section 11:
  - replicates: at least 3; settled once one more moves the mean by less than
    0.20 kcal/mol; at most 5.
  - overlap of the forward and reverse work distributions: a warning when all
    three estimates are below 0.01 (09m).
  - triangles: the signed sum of ddG around each triangle of the network,
    against 2 sigma of its propagated error.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import re
import subprocess
import time
from datetime import date, datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "README.md"
STATUS_MD = ROOT / "STATUS.md"
HISTORY = ROOT / "outputs" / "status" / "history.csv"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
# Finished runs moved out of a planned slot so the slot could be run again
# under the current settings (outputs/pmx_runs_earlier/README.md). Listed,
# never counted, and never able to make a slot look done.
EARLIER_ROOT = ROOT / "outputs" / "pmx_runs_earlier"
NET_DIR = ROOT / "outputs" / "network"
CFG = ROOT / "configs"
START = "<!-- STATUS:START -->"
END = "<!-- STATUS:END -->"

FFS = ("gaff2", "openff230")

# Files whose appearance after a summary means the run is being redone.
# Diagnostics written after the summary (09e, 09j, a pose check) do not count.
SIM_SUFFIXES = {".cpt", ".log", ".xvg", ".edr", ".trr", ".xtc", ".tpr"}


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# One implementation of the replicate statistics and of "is this run on plan",
# borrowed from 09j rather than copied, so the status and the json files can
# never disagree.
_agg = _load("_agg", Path(__file__).resolve().parent / "09j_aggregate_replicates.py")

# The overlap estimates come from 09m for the same reason. It needs numpy; if
# this is run under an interpreter without it the overlap columns say so and
# everything else still works.
try:
    WORK = _load("_work", Path(__file__).resolve().parent / "09m_work_diagnostics.py")
except Exception:                                             # pragma: no cover
    WORK = None

# Pipeline stage -> the artifact that proves it is finished.
STAGES = [
    ("prep", "Receptor prep<br/>loop graft + EM",
     "data/prepared/receptor_loop_fixed_capped.pdb"),
    ("env", "GROMACS 2025.6<br/>+ dual-FF env",
     ".local/gromacs-2025.6/bin/gmx"),
    ("pilot", "10 ns pilot MD<br/>pose + protonation",
     "outputs/pilot_md/pilot_md_summary.json"),
    ("ligs", "55 species<br/>110 topologies",
     "outputs/ligands_55_manifest.csv"),
    ("net", "Network design", "outputs/network/production_plan.csv"),
    ("hyb", "pmx hybrids<br/>cross-FF verified",
     "outputs/network/hybrid_qc.csv"),
    ("prod", "RBFE production", None),                        # by count
    ("mle", "cinnabar MLE<br/>node dG +- sigma",
     "outputs/analysis/node_dG.csv"),
    ("cons", "Racemates<br/>+ two-FF consensus",
     "outputs/analysis/consensus.csv"),
    ("sub", "Submission", "outputs/submission/intermediate.csv"),
]


# ------------------------------------------------------------------ inputs
def read_plan() -> list[dict]:
    path = NET_DIR / "production_plan.csv"
    if not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh))


def read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except Exception:
        return {}


def planned_replicates() -> list[int]:
    """The replicate numbers the campaign owns, from the work split."""
    pools = read_json(CFG / "work_split.json").get("replicates") or {}
    reps = sorted({int(r) for v in pools.values() for r in v})
    return reps or [1, 2, 3]


def site() -> str:
    s = os.environ.get("ALCHEMI_SITE")
    if s:
        return s
    return "gpfs" if str(ROOT).startswith("/gpfs") else "desktop"


# ------------------------------------------------------------------ one run
def activity(d: Path, summary: Path) -> tuple[float, float]:
    """(newest mtime of any file, newest mtime of a simulation output)."""
    newest = sim = 0.0
    for p in d.rglob("*"):
        if p == summary or p.is_dir():
            continue
        try:
            m = p.stat().st_mtime
        except OSError:
            continue
        newest = max(newest, m)
        if p.suffix in SIM_SUFFIXES:
            sim = max(sim, m)
    return newest, sim


def run_overlap(d: Path) -> dict | None:
    """The three overlap estimates for one run, each the smaller of its legs.

    None if the work values are not on disk or 09m could not be loaded.
    """
    if WORK is None:
        return None
    per: dict[str, list[float]] = {"coefficient": [], "coefficient_kde": [],
                                   "coefficient_gauss": []}
    for leg in ("complex", "water"):
        f, r = d / leg / "work_fwd.dat", d / leg / "work_rev.dat"
        if not (f.exists() and r.exists()):
            return None
        try:
            wf, wr = WORK.read_work(f), WORK.read_work(r)
            if len(wf) < 3 or len(wr) < 3:
                return None
            ov = WORK.overlap(wf, wr, (sum(wf) / len(wf) + sum(wr) / len(wr)) / 2)
        except Exception:
            return None
        for k in per:
            if ov.get(k) is not None:
                per[k].append(ov[k])
    est = {k: min(v) for k, v in per.items() if len(v) == 2}
    if not est:
        return None
    best = max(est.values())
    return {"hist": est.get("coefficient"), "kde": est.get("coefficient_kde"),
            "gauss": est.get("coefficient_gauss"), "best": best,
            "warn": best < WORK.OVERLAP_WARN}


def classify(edge: str, ff: str, rep: int, d: Path, stall_s: float) -> dict:
    """What one run directory is: done / running / stalled, and on plan or not."""
    summary = d / "edge_summary.json"
    newest, sim = activity(d, summary)
    recent = (time.time() - newest) < stall_s if newest else False
    out = {"edge": edge, "ff": ff, "rep": rep, "dir": d, "summary": None,
           "why": None, "overlap": None}
    s = None
    if summary.exists():
        try:
            s = json.loads(summary.read_text())
        except json.JSONDecodeError:
            s = None
    if s is not None:
        redoing = sim > summary.stat().st_mtime + 60 and recent
        if not redoing:
            out.update(state="done", summary=s, why=_agg.off_plan(edge, s),
                       overlap=run_overlap(d))
            return out
    out["state"] = "running" if recent else "stalled"
    out["idle_h"] = (time.time() - newest) / 3600 if newest else None
    return out


def scan(plan: list[dict], stall_s: float) -> list[dict]:
    runs = []
    for root in (RUN_ROOT, EARLIER_ROOT):
        for row in plan:
            for ff in FFS:
                base = root / row["edge_id"] / ff
                if not base.is_dir():
                    continue
                for d in sorted(base.glob("r*")):
                    if not d.is_dir():
                        continue
                    try:
                        rep = int(d.name[1:])
                    except ValueError:
                        continue
                    r = classify(row["edge_id"], ff, rep, d, stall_s)
                    if root == EARLIER_ROOT:
                        if r["state"] != "done":
                            continue          # only finished runs were moved
                        # Earlier by definition, whatever off_plan can still
                        # tell: its fallback reads the slot the run USED to
                        # occupy, which a new run may have filled since.
                        r["moved_aside"] = True
                        r["why"] = r["why"] or ["moved aside"]
                    runs.append(r)
    return runs


# ------------------------------------------------------------------ judging
def replicate_verdict(vals: list[float], pol: dict) -> tuple[float | None, str]:
    """(how far the last replicate moved the mean, what to do about it)."""
    n = len(vals)
    floor, cap = pol["replicate_floor"], pol["replicate_cap"]
    thr = pol["replicate_settled_kcal"]
    move = None
    if n >= 2:
        move = abs(sum(vals) / n - sum(vals[:-1]) / (n - 1))
    if n < floor:
        # Not a demand for more runs: since 2026-12-24 the whole network runs
        # once before anything is repeated, and replicates then go where the
        # first pass says they are needed (notes/05 section 11, P4).
        return move, f"not judged ({n} run{'s' if n > 1 else ''})"
    if move is not None and move < thr:
        return move, "settled"
    if n < cap:
        return move, "one more"
    return move, f"still moving at {cap}"


def triangles(plan: list[dict]) -> list[tuple[str, str, str]]:
    adj: dict[str, set[str]] = {}
    for r in plan:
        a, b = r["species_A"], r["species_B"]
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    out = set()
    for a in adj:
        for b in adj[a]:
            for c in adj[a] & adj[b]:
                out.add(tuple(sorted((a, b, c))))
    return sorted(out)


def closures(plan: list[dict], results: dict, pol: dict) -> list[dict]:
    """Every triangle whose three edges all have a counted result, per FF."""
    by_pair = {frozenset((r["species_A"], r["species_B"])): r for r in plan}
    out = []
    for tri in triangles(plan):
        a, b, c = tri
        for ff in FFS:
            total, var, edges, ok = 0.0, 0.0, [], True
            for u, v in ((a, b), (b, c), (c, a)):
                row = by_pair[frozenset((u, v))]
                res = results.get((row["edge_id"], ff))
                if not res or res.get("ddG_err_kcal") is None:
                    ok = False
                    break
                sign = 1 if row["species_A"] == u else -1
                total += sign * res["ddG_mean_kcal"]
                var += res["ddG_err_kcal"] ** 2
                edges.append(row["edge_id"])
            if ok:
                sigma = math.sqrt(var)
                out.append({"ff": ff, "nodes": tri, "edges": edges,
                            "sum": total, "sigma": sigma,
                            "closes": abs(total) <= pol["closure_sigma"] * sigma})
    return out


# ------------------------------------------------------------------ queue
def cluster_queue(host: str) -> dict | None:
    """This project's jobs in one cluster's queue, or None if it cannot be asked.

    Told apart from the user's own jobs by the directory they were submitted
    from, which needs no naming convention to hold.
    """
    try:
        p = subprocess.run(
            ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=6", host,
             "squeue -h -r -u $(id -un) -o '%T|%r|%Z'"],
            capture_output=True, text=True, timeout=25)
    except Exception:
        return None
    if p.returncode != 0:
        return None
    q = {"running": 0, "waiting": 0, "held": 0}
    for line in p.stdout.splitlines():
        parts = line.strip().split("|")
        if len(parts) != 3 or "work/alchemi" not in parts[2]:
            continue
        if parts[0] == "RUNNING":
            q["running"] += 1
        elif parts[0] == "PENDING":
            q["held" if "Held" in parts[1] else "waiting"] += 1
    return q


# ------------------------------------------------------------------ collect
def collect(plan: list[dict], cfg: dict, ask_queue: bool) -> dict:
    planned = planned_replicates()
    pol = cfg["policy"]
    runs = scan(plan, cfg.get("stall_minutes", 45) * 60)
    tier_of = {r["edge_id"]: r["tier"] for r in plan}
    est_h = {r["edge_id"]: float(r.get("est_hours_per_ff") or 0) for r in plan}

    def counted(r):          # production: finished, on plan, a planned number
        return (r["state"] == "done" and not r["why"] and r["rep"] in planned
                and not r.get("moved_aside"))

    done = [r for r in runs if counted(r)]
    earlier = [r for r in runs if r["state"] == "done" and not counted(r)]
    running = [r for r in runs if r["state"] == "running"]
    stalled = [r for r in runs if r["state"] == "stalled"]
    total = len(plan) * len(FFS) * len(planned)

    # Hours per run by tier: measured on counted runs where there are any,
    # the plan's own estimate where there are none.
    tiers: dict[str, dict] = {}
    for row in plan:
        t = tiers.setdefault(row["tier"], {"edges": 0, "done": 0, "hours": 0.0,
                                           "plan_h": 0.0, "timed": 0})
        t["edges"] += 1
        t["plan_h"] += est_h[row["edge_id"]]
    for r in done:
        t = tiers[tier_of[r["edge"]]]
        t["done"] += 1
        # A run that was interrupted and resumed records only the time of its
        # last invocation, and 09b marks it total_wall_hours_is_cost = false.
        # Such a run is finished but says nothing about what a run costs: the
        # first counted run of this campaign was one (0.58 h for about 1.5 h
        # of work), and for an hour it cut the tier-A estimate to a third.
        if r["summary"].get("total_wall_hours_is_cost") is not False:
            t["timed"] += 1
            t["hours"] += float(r["summary"].get("total_wall_hours") or 0.0)
    # The replicates the dispatcher is actually submitting right now
    # (configs/dispatch.json). That is usually a prefix of `planned`: the
    # whole network once before anything is repeated. The cap of 5 is what
    # the plan allows, not what is queued, so a finish date computed from the
    # cap answers a question nobody asked.
    scope = planned
    disp = read_json(CFG / "dispatch.json")
    if disp.get("replicates"):
        scope = [int(r) for r in disp["replicates"] if int(r) in planned] or planned
    scope_edges: set[str] | None = None
    only_spec = disp.get("only_edges")
    if isinstance(only_spec, str) and (ROOT / only_spec).is_file():
        scope_edges = {tok for line in (ROOT / only_spec).read_text().splitlines()
                       for tok in line.split("#", 1)[0].replace(",", " ").split()}
    elif isinstance(only_spec, list):
        scope_edges = {str(x).strip() for x in only_spec if str(x).strip()}

    remaining_h = scope_remaining_h = 0.0
    for name, t in tiers.items():
        t["total"] = t["edges"] * len(FFS) * len(planned)
        n_scope_edges = (sum(1 for row in plan
                             if row["tier"] == name and row["edge_id"] in scope_edges)
                         if scope_edges is not None else t["edges"])
        t["scope_edges"] = n_scope_edges
        t["scope_total"] = n_scope_edges * len(FFS) * len(scope)
        if t["timed"]:
            t["h_per_run"] = t["hours"] / t["timed"]
            t["basis"] = f"measured on {t['timed']}"
        else:
            t["h_per_run"], t["basis"] = t["plan_h"] / t["edges"], "plan"
        t["remaining_h"] = (t["total"] - t["done"]) * t["h_per_run"]
        remaining_h += t["remaining_h"]
        t["scope_done"] = sum(
            1 for r in done
            if tier_of.get(r["edge"]) == name and r["rep"] in scope
            and (scope_edges is None or r["edge"] in scope_edges)
        )
        t["scope_remaining_h"] = max(0, t["scope_total"] - t["scope_done"]) * t["h_per_run"]
        scope_remaining_h += t["scope_remaining_h"]

    # Results per edge and force field, counted runs only.
    results: dict[tuple[str, str], dict] = {}
    for key in sorted({(r["edge"], r["ff"]) for r in done}):
        mine = sorted((r for r in done if (r["edge"], r["ff"]) == key),
                      key=lambda r: r["rep"])
        agg = _agg.aggregate(*key) or {}
        vals = [r["summary"]["ddG_BAR_kcal"] for r in mine]
        n = len(vals)
        mean = sum(vals) / n
        # 09j's error on the mean where its replicate set is the same as ours;
        # otherwise the same definition, recomputed on the counted runs.
        if agg.get("replicates") == [r["rep"] for r in mine]:
            err = agg.get("ddG_err_kcal")
        else:
            boots = [r["summary"].get("ddG_BAR_err_kcal") or 0.0 for r in mine]
            cands = [sum(boots) / n / math.sqrt(n)]
            if n > 1:
                sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (n - 1))
                cands.append(sd / math.sqrt(n))
            err = max(cands)
        move, verdict = replicate_verdict(vals, pol)
        ovs = [r["overlap"] for r in mine if r["overlap"]]
        results[key] = {
            "tier": tier_of[key[0]], "reps": [r["rep"] for r in mine], "n": n,
            "ddG_mean_kcal": mean, "ddG_err_kcal": err,
            "move": move, "verdict": verdict,
            "overlap_lowest": min((o["best"] for o in ovs), default=None),
            "overlap_warned": sum(o["warn"] for o in ovs),
            "overlap_known": len(ovs),
            "hours": sum(float(r["summary"].get("total_wall_hours") or 0)
                         for r in mine),
        }
    cl = closures(plan, results, pol)
    for key, res in results.items():
        mine = [c for c in cl if c["ff"] == key[1] and key[0] in c["edges"]]
        res["tri_total"] = len(mine)
        res["tri_close"] = sum(c["closes"] for c in mine)

    here = site()
    queue = {}
    if ask_queue and here == "desktop":
        for name, host in (cfg.get("hosts") or {}).items():
            queue[name] = cluster_queue(host)

    by_site: dict[str, int] = {}
    for r in done:
        s = (r["summary"].get("provenance") or {}).get("site") or "not recorded"
        by_site[s] = by_site.get(s, 0) + 1

    return {
        "planned": planned, "total": total, "done": done, "earlier": earlier,
        "running": running, "stalled": stalled, "tiers": tiers,
        "remaining_h": remaining_h, "results": results, "closures": cl,
        "scope": scope,
        "scope_edges": len(scope_edges) if scope_edges is not None else None,
        "scope_total": sum(t["scope_total"] for t in tiers.values()),
        "scope_done": sum(t["scope_done"] for t in tiers.values()),
        "scope_remaining_h": scope_remaining_h,
        "n_triangles": len(triangles(plan)), "queue": queue, "by_site": by_site,
        "site": here, "pol": pol,
        "hours_counted": sum(float(r["summary"].get("total_wall_hours") or 0)
                             for r in done),
        "hours_all": sum(float(r["summary"].get("total_wall_hours") or 0)
                         for r in done + earlier),
    }


# ------------------------------------------------------------------ history
HIST_FIELDS = ["date", "planned_runs", "done", "running_here", "stalled",
               "earlier_settings_runs", "gpu_hours_counted", "gpu_hours_all",
               "remaining_gpu_hours", "edge_ff_with_result", "settled",
               "still_moving_at_cap", "low_overlap_runs", "triangles_complete",
               "triangles_not_closing"]


def history_row(st: dict) -> dict:
    res = st["results"].values()
    return {
        "date": date.today().isoformat(),
        "planned_runs": st["total"], "done": len(st["done"]),
        "running_here": len(st["running"]), "stalled": len(st["stalled"]),
        "earlier_settings_runs": len(st["earlier"]),
        "gpu_hours_counted": round(st["hours_counted"], 1),
        "gpu_hours_all": round(st["hours_all"], 1),
        "remaining_gpu_hours": round(st["remaining_h"]),
        "edge_ff_with_result": len(st["results"]),
        "settled": sum(r["verdict"] == "settled" for r in res),
        "still_moving_at_cap": sum(r["verdict"].startswith("still") for r in res),
        "low_overlap_runs": sum(bool(r["overlap"] and r["overlap"]["warn"])
                                for r in st["done"]),
        "triangles_complete": len(st["closures"]),
        "triangles_not_closing": sum(not c["closes"] for c in st["closures"]),
    }


def read_history() -> list[dict]:
    if not HISTORY.exists():
        return []
    with HISTORY.open() as fh:
        return list(csv.DictReader(fh))


def write_history(row: dict) -> None:
    """One row per day; a second run on the same day replaces that day's row."""
    rows = [r for r in read_history() if r.get("date") != row["date"]]
    rows.append({k: str(v) for k, v in row.items()})
    rows.sort(key=lambda r: r["date"])
    HISTORY.parent.mkdir(parents=True, exist_ok=True)
    with HISTORY.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=HIST_FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def observed_pace(done_now: int) -> tuple[float, int] | None:
    """(counted runs finished per day, over how many days), from the history."""
    today = date.today()
    prior = []
    for r in read_history():
        try:
            d = date.fromisoformat(r["date"])
            prior.append((d, int(r["done"])))
        except (KeyError, ValueError):
            continue
    prior = [(d, n) for d, n in prior if d < today]
    if not prior:
        return None
    # The oldest day within the last week: long enough to average over a
    # queue's bad day, short enough to follow a change in how many GPUs run.
    window = [(d, n) for d, n in prior if (today - d).days <= 7] or prior[-1:]
    d0, n0 = min(window)
    span = (today - d0).days
    return ((done_now - n0) / span, span) if span > 0 else None


# ------------------------------------------------------------------ render
def bar(done: int, total: int, width: int = 24) -> str:
    if total <= 0:
        return "-"
    filled = round(width * done / total)
    return "`" + "#" * filled + "." * (width - filled) + "`"


def mermaid(plan: list[dict], st: dict, cfg: dict) -> str:
    n_done, total = len(st["done"]), st["total"]
    lines = ["```mermaid", "flowchart LR"]
    klass: dict[str, str] = {}
    for key, label, evidence in STAGES:
        if key == "prod":
            n_done, total = st["scope_done"], st["scope_total"]
            state = ("done" if total and n_done >= total
                     else "active" if n_done or st["running"] else "todo")
            n_ed = st.get("scope_edges") or len(plan)
            ed_word = f"{n_ed} priority edges" if st.get("scope_edges") else f"{len(plan)} edges"
            label = (f"{label}<br/>{ed_word} x {len(FFS)} FF x "
                     f"{len(st['scope'])} replicate"
                     + ("s" if len(st["scope"]) > 1 else "")
                     + f"<br/>{n_done}/{total}")
        else:
            state = "done" if evidence and (ROOT / evidence).exists() else "todo"
            if key == "net":
                label += f"<br/>{len(plan)} edges / {st['n_triangles']} triangles"
            if key == "sub":
                label += f"<br/>{cfg['deadlines']['intermediate']}"
        klass[key] = state
        lines.append(f'    {key}["{label}"]')
    lines.append("    " + " --> ".join(k for k, _, _ in STAGES))
    lines += [
        "    classDef done fill:#c8e6c9,stroke:#2e7d32,color:#1b5e20;",
        "    classDef active fill:#fff3c4,stroke:#f9a825,color:#6d4c00;",
        "    classDef todo fill:#eceff1,stroke:#b0bec5,color:#546e7a;",
    ]
    for state in ("done", "active", "todo"):
        members = [k for k, v in klass.items() if v == state]
        if members:
            lines.append(f"    class {','.join(members)} {state};")
    lines.append("```")
    return "\n".join(lines)


def pace_lines(st: dict, cfg: dict) -> list[str]:
    """When the work now being submitted will be finished.

    About the scope the dispatcher is actually running, not the cap of 5
    replicates: a date computed from the cap is a date for work nobody has
    asked for, and it was being read as the campaign's finish date.
    """
    today = date.today()
    n_gpu = sum((cfg.get("gpus") or {}).values()) or 1
    scoped = st["scope"] != st["planned"] or bool(st.get("scope_edges"))
    remaining = st["scope_remaining_h"] if scoped else st["remaining_h"]
    days_needed = remaining / 24 / n_gpu
    finish = today + timedelta(days=math.ceil(days_needed))
    ed_phrase = (f"{st['scope_edges']} priority edges"
                 if st.get("scope_edges") else "every edge")
    what = (f"replicate{'s' if len(st['scope']) > 1 else ''} "
            f"{', '.join(str(r) for r in st['scope'])} of {ed_phrase} in both "
            f"force fields" if scoped else "the whole plan")
    L = [f"**Being run now:** {what} — {st['scope_done']}/{st['scope_total']} "
         f"done, **~{remaining:.0f} GPU-h left**, which is ~{days_needed:.1f} "
         f"days on {n_gpu} GPUs "
         f"({', '.join(f'{k} {v}' for k, v in cfg['gpus'].items())}) if every "
         f"one of them runs without a gap — finishing about "
         f"**{finish.isoformat()}**."]
    if scoped:
        L.append(f"The whole plan, if every edge went to "
                 f"{st['planned'][-1]} replicates, would be "
                 f"~{st['remaining_h']:.0f} GPU-h more. Whether to run any of "
                 f"it is decided after this pass; `configs/dispatch.json` "
                 f"says what is queued.")
    pace = observed_pace(len(st["done"]))
    left = (st["scope_total"] - st["scope_done"]) if scoped else st["total"] - len(st["done"])
    if pace and pace[0] > 0:
        eta = today + timedelta(days=math.ceil(left / pace[0]))
        L.append(f"Measured pace: **{pace[0]:.1f} runs/day** over the last "
                 f"{pace[1]} day(s), which finishes those {left} about "
                 f"**{eta.isoformat()}**. The runs left are not an average "
                 f"mix of tiers, so the GPU-hour figure above is the better "
                 f"of the two.")
    elif pace:
        L.append(f"Measured pace: no counted run finished in the last "
                 f"{pace[1]} day(s).")
    else:
        L.append("Measured pace: not yet — the history has no earlier day to "
                 "compare with.")
    for name, when in (cfg.get("deadlines") or {}).items():
        d = date.fromisoformat(when)
        margin = (d - finish).days
        L.append(f"- {name} deadline **{when}**: {(d - today).days} days away; "
                 f"at full capacity what is being run finishes "
                 f"{abs(margin)} days {'before' if margin >= 0 else 'AFTER'} it.")
    return L


def where_table(st: dict, cfg: dict) -> list[str]:
    L = ["| where | GPUs | finished | running | waiting | held |",
         "|---|---|---|---|---|---|"]
    for name, n in (cfg.get("gpus") or {}).items():
        fin = st["by_site"].get(name, 0)
        if name == "desktop":
            run = str(len(st["running"])) if st["site"] == "desktop" else "?"
            L.append(f"| {name} | {n} | {fin} | {run} | — | — |")
            continue
        q = st["queue"].get(name)
        if q is None:
            cells = "not asked | not asked | not asked" if name not in st["queue"] \
                else "no answer | no answer | no answer"
        else:
            cells = f"{q['running']} | {q['waiting']} | {q['held']}"
        L.append(f"| {name} | {n} | {fin} | {cells} |")
    other = sum(v for k, v in st["by_site"].items() if k not in cfg["gpus"])
    if other:
        L.append(f"| site not recorded | | {other} | | | |")
    return L


def dispatch_lines() -> list[str]:
    """What 09w_dispatch.py found on its last pass, if it has ever run.

    The table above counts results that are on this disk. This is the shared
    record on /gpfs, which also knows what a cluster has finished and not yet
    sent home, and what each site has taken and is working on.
    """
    snap = read_json(ROOT / "outputs" / "status" / "dispatch.json")
    if not snap:
        return []
    reps = ", ".join(str(r) for r in snap.get("replicates", []))
    by = ", ".join(f"{k} {v}" for k, v in sorted(snap.get("finished_by", {}).items()))
    ed_phrase = (f"{snap['n_edges']} priority edges"
                 if snap.get("n_edges") else "every edge")
    L = [f"**Shared list** (replicate {reps} of {ed_phrase}, gaff2 first and "
         f"then openff230): **{snap.get('finished', 0)} / {snap.get('planned', 0)} "
         f"finished**" + (f" ({by})" if by else "")
         + f", {snap.get('taken', 0)} being run, {snap.get('free', 0)} not yet "
         f"taken. Jobs are submitted automatically; last pass "
         f"{str(snap.get('time', '?'))[:16].replace('T', ' ')}."]
    for name, info in (snap.get("sites") or {}).items():
        if info.get("stopped_because"):
            L.append(f"- **{name} is stopped and needs a look:** "
                     f"{info['stopped_because']}.")
        elif info.get("enabled") is False:
            L.append(f"- {name} is switched off in `configs/dispatch.json`.")
        elif info.get("queue") == "no answer":
            L.append(f"- {name}: its queue could not be read on the last pass.")
    return L + [""]


def render_readme(plan: list[dict], st: dict, cfg: dict) -> str:
    n_done, total = len(st["done"]), st["total"]
    res = st["results"].values()
    warned = sum(bool(r["overlap"] and r["overlap"]["warn"]) for r in st["done"])
    bad_tri = sum(not c["closes"] for c in st["closures"])
    pol = st["pol"]
    L = [START, "",
         f"## Status — {datetime.now().strftime('%Y-%m-%d %H:%M')}", "",
         "<!-- Generated by scripts/10_status.py from the files on disk. Do "
         "not edit between the markers: run the script instead. -->", "",
         mermaid(plan, st, cfg), "",
         f"**{st['scope_done']} / {st['scope_total']} runs of the current pass "
         f"finished** {bar(st['scope_done'], st['scope_total'])} "
         f"({100 * st['scope_done'] / max(st['scope_total'], 1):.1f}%), "
         f"{st['hours_counted']:.1f} GPU-h spent. A run counts only if it was "
         f"made under the plan's current settings."
         + (f" Across every replicate the plan allows "
            f"({st['planned'][0]}–{st['planned'][-1]}), {n_done} of {total}."
            if st["scope"] != st["planned"] or st.get("scope_edges") else ""), ""]
    L += pace_lines(st, cfg) + [""]
    L += where_table(st, cfg) + [""]
    L += dispatch_lines()
    L += ["**What the finished runs say** (rules: "
          "`notes/05_decisions_and_automation.md` §11)", "",
          f"- Edge × force field with a result: **{len(st['results'])}** of "
          f"{len(plan) * len(FFS)}. Settled (≥ {pol['replicate_floor']} "
          f"replicates and the last one moved the mean by < "
          f"{pol['replicate_settled_kcal']:.2f} kcal/mol): "
          f"**{sum(r['verdict'] == 'settled' for r in res)}**. Still moving "
          f"at {pol['replicate_cap']}: "
          f"**{sum(r['verdict'].startswith('still') for r in res)}**.",
          f"- Low-overlap warnings: **{warned}** of {n_done} runs.",
          f"- Triangles with all three edges done: **{len(st['closures'])}** "
          f"of {st['n_triangles'] * len(FFS)}; not closing within "
          f"{pol['closure_sigma']:g}σ: **{bad_tri}**.", ""]
    extra = []
    if st["earlier"]:
        extra.append(f"{len(st['earlier'])} runs finished under earlier "
                     f"settings or as protocol tests "
                     f"({st['hours_all'] - st['hours_counted']:.0f} GPU-h)")
    if st["stalled"]:
        extra.append(f"{len(st['stalled'])} run directories with no result "
                     f"and no activity for {cfg.get('stall_minutes', 45)} min")
    if extra:
        L += ["On disk and not counted: " + "; ".join(extra) + ".", ""]
    L += ["Per-edge results, triangles and the uncounted runs: "
          "[STATUS.md](STATUS.md). Day-by-day history: "
          "`outputs/status/history.csv`.", "",
          "<sub>Refresh with `.local/alchemi_env/bin/python "
          "scripts/10_status.py`. It also runs by itself when a campaign "
          "finishes a run and when cluster results are collected.</sub>", "",
          END]
    return "\n".join(L)


# What marks a run as simply the plan as it stood before 2026-12-24, as
# opposed to a deliberate variation. Stripped from the label so that runs of
# one protocol land in one group whether or not they recorded their discard.
_EARLIER_BASELINE = ("switches (plan", "no state-B minimisation",
                     "frame discard not recorded", "after the first 20%")


def earlier_label(r: dict) -> str:
    """Why an uncounted run is uncounted, in a few words."""
    why = r["why"] or []
    if not why:
        return "current settings, replicate number outside the plan"
    varied = [w.removesuffix(" (test)") for w in why
              if not any(m in w for m in _EARLIER_BASELINE)]
    # Before 2026-12-24 state-B minimisation was itself the thing under test.
    if r["summary"].get("state_b_minimised") and len(varied) < len(why):
        varied.append("state B minimised (a test at the time)")
    return ("test: " + "; ".join(varied)) if varied else "earlier baseline"


def _fmt(v, spec="+.3f", none="—"):
    return none if v is None else format(v, spec)


def render_status_md(plan: list[dict], st: dict, cfg: dict) -> str:
    pol = st["pol"]
    L = ["# Status", "",
         f"Generated {datetime.now().strftime('%Y-%m-%d %H:%M')} by "
         "`scripts/10_status.py` from the files on disk. Do not edit: run the "
         "script.", "",
         f"**{len(st['done'])} / {st['total']} production runs finished.** "
         "A run counts when it has a planned replicate number "
         f"({st['planned'][0]}–{st['planned'][-1]}) and was made under the "
         "plan's current settings: switch count and length, equilibration "
         "length, state-B minimisation, frames taken after the first third, "
         "no pocket water placed.", ""]

    # ---- results --------------------------------------------------------
    L += ["## Results so far", ""]
    if not st["results"]:
        L += ["No production run has finished under the current settings yet.",
              ""]
    else:
        L += [f"ΔΔG is the mean over replicates in kcal/mol; ± is the error on "
              f"that mean (the larger of the replicate standard error and the "
              f"bootstrap error). *Last replicate moved* is how far the newest "
              f"replicate shifted the mean; under "
              f"{pol['replicate_settled_kcal']:.2f} with at least "
              f"{pol['replicate_floor']} replicates the edge is settled. "
              f"*Overlap* is the lowest run's forward/reverse work overlap, "
              f"taking the largest of the three estimates; a warning needs "
              f"all three under {WORK.OVERLAP_WARN if WORK else 0.01}. "
              f"*Triangles* is how many of the finished triangles through "
              f"this edge close within {pol['closure_sigma']:g}σ.", "",
              "| edge | FF | tier | replicates | ΔΔG | last replicate moved "
              "| replicates verdict | overlap | overlap warnings | triangles "
              "| GPU-h |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
        for (edge, ff), r in sorted(st["results"].items()):
            ddg = (f"{r['ddG_mean_kcal']:+.3f} ± {r['ddG_err_kcal']:.3f}"
                   if r["ddG_err_kcal"] is not None
                   else f"{r['ddG_mean_kcal']:+.3f}")
            warn = (f"{r['overlap_warned']} of {r['overlap_known']}"
                    if r["overlap_known"] else "no work values")
            tri = (f"{r['tri_close']} of {r['tri_total']}"
                   if r["tri_total"] else "—")
            L.append(f"| `{edge}` | `{ff}` | {r['tier']} "
                     f"| {r['n']}/{pol['replicate_cap']} | {ddg} "
                     f"| {_fmt(r['move'], '.3f')} | {r['verdict']} "
                     f"| {_fmt(r['overlap_lowest'], '.3f')} | {warn} | {tri} "
                     f"| {r['hours']:.1f} |")
        L.append("")

    # ---- triangles ------------------------------------------------------
    L += ["## Triangles", ""]
    if not st["closures"]:
        L += [f"None of the {st['n_triangles']} triangles has all three edges "
              "finished in one force field yet.", ""]
    else:
        L += ["| triangle | FF | sum of ΔΔG | σ | closes |", "|---|---|---|---|---|"]
        for c in sorted(st["closures"], key=lambda c: -abs(c["sum"]) / max(c["sigma"], 1e-9)):
            L.append(f"| {' – '.join(c['nodes'])} | `{c['ff']}` "
                     f"| {c['sum']:+.3f} | {c['sigma']:.3f} "
                     f"| {'yes' if c['closes'] else '**no**'} |")
        L.append("")

    # ---- cost -----------------------------------------------------------
    L += ["## Cost by tier", "",
          "| tier | edges | runs finished | hours per run | left |",
          "|---|---|---|---|---|"]
    for name in sorted(st["tiers"]):
        t = st["tiers"][name]
        L.append(f"| {name} | {t['edges']} | {t['done']}/{t['total']} "
                 f"| {t['h_per_run']:.2f} ({t['basis']}) "
                 f"| {t['remaining_h']:.0f} GPU-h |")
    L.append("")

    # ---- in flight ------------------------------------------------------
    if st["running"]:
        L += ["## Running on this machine", ""]
        L += [f"- `{r['edge']}` `{r['ff']}` r{r['rep']}" for r in st["running"]]
        L.append("")
    if st["stalled"]:
        L += ["## Started, no result, no recent activity", "",
              "A run directory without a summary that nothing has written to "
              f"for {cfg.get('stall_minutes', 45)} minutes. Either it failed or "
              "it is waiting its turn in a campaign.", ""]
        for r in sorted(st["stalled"], key=lambda r: (r["edge"], r["ff"], r["rep"])):
            idle = f"{r['idle_h']:.0f} h idle" if r.get("idle_h") is not None else "empty"
            L.append(f"- `{r['edge']}` `{r['ff']}` r{r['rep']} — {idle}")
        L.append("")

    # ---- uncounted ------------------------------------------------------
    if st["earlier"]:
        groups: dict[tuple, list[dict]] = {}
        for r in st["earlier"]:
            groups.setdefault((r["edge"], r["ff"], earlier_label(r)),
                              []).append(r)
        L += ["<details>",
              f"<summary><b>Not counted: {len(st['earlier'])} runs under "
              "earlier settings or made as protocol tests</b></summary>", "",
              "Kept as evidence for the protocol decisions in "
              "`notes/04_evidence_and_verdicts.md`. Grouped by what sets them "
              "apart from the current plan; runs in one group share one "
              "protocol, runs in different groups do not and are never "
              "averaged together. *Earlier baseline* is the plan as it stood "
              "before 2026-12-24: 80 switches in tier A (now 100), no "
              "state-B minimisation, frames taken after the first 20 % (now a "
              "third). A run from before that day that does not record its "
              "frame discard used 20 %: the code had no other value.", "",
              "| edge | FF | differs from the plan by | replicates | ΔΔG mean "
              "| SD | last moved | overlap warnings |",
              "|---|---|---|---|---|---|---|---|"]
        for (edge, ff, why), rs in sorted(groups.items()):
            rs.sort(key=lambda r: r["rep"])
            vals = [r["summary"].get("ddG_BAR_kcal") for r in rs]
            vals = [v for v in vals if isinstance(v, (int, float))]
            n = len(vals)
            mean = sum(vals) / n if n else None
            sd = (math.sqrt(sum((v - mean) ** 2 for v in vals) / (n - 1))
                  if n > 1 else None)
            move = (abs(mean - sum(vals[:-1]) / (n - 1)) if n > 1 else None)
            ovs = [r["overlap"] for r in rs if r["overlap"]]
            warn = (f"{sum(o['warn'] for o in ovs)} of {len(ovs)}"
                    if ovs else "no work values")
            L.append(f"| `{edge}` | `{ff}` | {why} "
                     f"| {', '.join('r' + str(r['rep']) for r in rs)} "
                     f"| {_fmt(mean)} | {_fmt(sd, '.3f')} "
                     f"| {_fmt(move, '.3f')} | {warn} |")
        L += ["", "</details>", ""]
    return "\n".join(L)


# ------------------------------------------------------------------ main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--show", action="store_true",
                    help="print both documents instead of writing anything")
    ap.add_argument("--no-queue", action="store_true",
                    help="do not ask the clusters what is queued (no ssh)")
    args = ap.parse_args()

    plan = read_plan()
    if not plan:
        raise SystemExit("no production_plan.csv — run 08d first")
    cfg = read_json(CFG / "status.json")
    if not cfg.get("policy") or not cfg.get("deadlines"):
        raise SystemExit("configs/status.json is missing or incomplete")

    here = site()
    if here != "desktop" and not args.show:
        # The clusters share one checkout over /gpfs, and a tracked file
        # rewritten there blocks the next push from the desktop. The desktop
        # is the analysis site; the status is written there.
        print(f"10_status: on '{here}', nothing written — the status files "
              f"are generated on the desktop. Use --show to print them.")
        return

    st = collect(plan, cfg, ask_queue=not args.no_queue)
    block = render_readme(plan, st, cfg)
    page = render_status_md(plan, st, cfg)

    if args.show:
        print(block)
        print("\n" + "=" * 30 + " STATUS.md " + "=" * 30 + "\n")
        print(page)
        return

    text = README.read_text()
    if START not in text or END not in text:
        raise SystemExit(
            f"README.md has no {START} / {END} markers — add them where the "
            f"status block should go.")
    README.write_text(re.sub(re.escape(START) + r".*?" + re.escape(END),
                             lambda _: block, text, flags=re.S))
    STATUS_MD.write_text(page + "\n")
    write_history(history_row(st))
    print(f"updated README.md ({len(block.splitlines())} lines), STATUS.md "
          f"({len(page.splitlines())} lines), "
          f"{HISTORY.relative_to(ROOT)} ({len(read_history())} day(s))")


if __name__ == "__main__":
    main()

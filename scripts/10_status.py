#!/usr/bin/env python
"""
10 — Regenerate the status block in README.md from what is actually on disk.

The point of this script is that progress is never typed by hand. Every number
below is read from a real artifact -- a manifest, a plan, an edge_summary.json --
so the README cannot drift from the run. Re-run it any time:

    .local/alchemi_env/bin/python scripts/10_status.py        # rewrite README.md
    .local/alchemi_env/bin/python scripts/10_status.py --show # print, change nothing

It replaces only the text between the STATUS markers; everything else in the
README is left alone.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import re
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "README.md"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
NET_DIR = ROOT / "outputs" / "network"
START = "<!-- STATUS:START -->"
END = "<!-- STATUS:END -->"

FFS = ("gaff2", "openff230")

# Three independent replicates per edge and force field, following Gapsys
# et al. 2020. Progress is counted in replicates, not edges: two of three
# finished is real progress, and reporting it as "0 edges done" would hide it.
N_REPLICATES = 3

# GPUs the campaign can draw on: one RTX 4090 in the desktop and two on the ada
# login node. Used only to turn GPU-hours into wall-clock days, so that the
# remaining-time figure means what a reader assumes it means.
N_GPUS = 3

# One implementation of the replicate statistics, borrowed from 09j rather
# than copied, so the README and the json files can never disagree.
_spec = importlib.util.spec_from_file_location(
    "_agg", Path(__file__).resolve().parent / "09j_aggregate_replicates.py")
_agg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_agg)

# Pipeline stage -> the artifact that proves it is finished. A stage with no
# evidence file is upcoming; the production stage is scored by edge count.
STAGES = [
    ("prep", "Receptor prep<br/>loop graft + EM",
     "data/prepared/receptor_loop_fixed_capped.pdb"),
    ("env", "GROMACS 2025.6<br/>+ dual-FF env",
     ".local/gromacs-2025.6/bin/gmx"),
    ("pilot", "10 ns pilot MD<br/>pose + protonation",
     "outputs/pilot_md/pilot_md_summary.json"),
    ("ligs", "55 species<br/>110 topologies",
     "outputs/ligands_55_manifest.csv"),
    ("net", "Network design<br/>108 edges / 54 cycles",
     "outputs/network/production_plan.csv"),
    ("hyb", "216 pmx hybrids<br/>cross-FF verified",
     "outputs/network/hybrid_qc.csv"),
    ("prod", "RBFE production<br/>216 edges x 3 replicates", None),  # by count
    ("mle", "cinnabar MLE<br/>node dG +- sigma",
     "outputs/analysis/node_dG.csv"),
    ("cons", "Racemates<br/>+ two-FF consensus",
     "outputs/analysis/consensus.csv"),
    ("sub", "Submission<br/>2027-01-15",
     "outputs/submission/intermediate.csv"),
]

# Fallback wall-clock per edge (hours) for tiers with nothing finished yet.
# Measured on the MPS pipeline; tier C is the -d 1.5 charge-bridge figure.
TIER_FALLBACK_H = {"A_standard": 0.67, "B_extended": 1.05, "C_heavy": 3.70}


def bar(done: int, total: int, width: int = 24) -> str:
    if total <= 0:
        return "-"
    filled = round(width * done / total)
    return "`" + "#" * filled + "." * (width - filled) + "`"


def read_plan() -> list[dict]:
    path = NET_DIR / "production_plan.csv"
    if not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh))


def newest_mtime(d: Path, skip: Path) -> float:
    newest = 0.0
    for p in d.rglob("*"):
        if p == skip or p.is_dir():
            continue
        try:
            newest = max(newest, p.stat().st_mtime)
        except OSError:
            pass
    return newest


def edge_state(edge_id: str, ff: str, replicate: int) -> tuple[str, dict | None]:
    """done (summary written) / running (set up, or being rerun) / pending.

    A summary alone does not mean done: an edge that is being rerun -- a wider
    box, a longer equilibration -- still carries the previous run's summary
    until the new one lands. Files newer than the summary mean a run is in
    flight, and the stale numbers must not be reported as current.
    """
    d = RUN_ROOT / edge_id / ff / f"r{replicate}"
    summary = d / "edge_summary.json"
    if summary.exists():
        if newest_mtime(d, summary) > summary.stat().st_mtime + 60:
            return "running", None
        try:
            return "done", json.loads(summary.read_text())
        except json.JSONDecodeError:
            return "running", None
    if d.exists():
        return "running", None
    return "pending", None


def collect(plan: list[dict]) -> dict:
    out: dict = {"edges": {}, "by_ff": {}, "by_tier": {}}
    for ff in FFS:
        out["by_ff"][ff] = {"done": 0, "running": 0, "pending": 0, "hours": 0.0}
    for row in plan:
        eid, tier = row["edge_id"], row["tier"]
        out["by_tier"].setdefault(
            tier, {"done": 0, "total": 0, "hours": 0.0, "timed": 0})
        for ff in FFS:
            for rep in range(1, N_REPLICATES + 1):
                state, summary = edge_state(eid, ff, rep)
                out["by_tier"][tier]["total"] += 1
                out["by_ff"][ff][state] += 1
                if state == "done" and summary:
                    h = float(summary.get("total_wall_hours") or 0.0)
                    out["by_ff"][ff]["hours"] += h
                    out["by_tier"][tier]["done"] += 1
                    # Only runs that used the MPS parallel switching pipeline
                    # may inform the remaining-time estimate. The tier-A pilot
                    # ran the switches serially at 3x the cost, and projecting
                    # 108 edges from it would overstate the campaign by weeks.
                    if int(summary.get("par") or 1) > 1:
                        out["by_tier"][tier]["hours"] += h
                        out["by_tier"][tier]["timed"] += 1
            agg = _agg.aggregate(eid, ff)
            if agg:
                out["edges"][f"{eid}:{ff}"] = agg
    return out


def tier_mean_h(stats: dict, tier: str) -> float:
    t = stats["by_tier"].get(tier, {})
    if t.get("timed"):
        return t["hours"] / t["timed"], "measured"
    return TIER_FALLBACK_H.get(tier, 1.0), "estimate"


def mermaid(stats: dict, n_edge_legs: int) -> str:
    done_prod = sum(stats["by_ff"][ff]["done"] for ff in FFS)
    lines = ["```mermaid", "flowchart LR"]
    klass: dict[str, str] = {}
    for key, label, evidence in STAGES:
        if key == "prod":
            state = ("done" if done_prod >= n_edge_legs and n_edge_legs
                     else "active" if done_prod else "todo")
            label = f"{label}<br/>{done_prod}/{n_edge_legs}"
        else:
            state = "done" if evidence and (ROOT / evidence).exists() else "todo"
        klass[key] = state
        lines.append(f'    {key}["{label}"]')
    ids = [k for k, _, _ in STAGES]
    lines.append("    " + " --> ".join(ids))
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


def render(plan: list[dict], stats: dict) -> str:
    n_legs = len(plan) * len(FFS) * N_REPLICATES
    done_total = sum(stats["by_ff"][ff]["done"] for ff in FFS)
    hours_total = sum(stats["by_ff"][ff]["hours"] for ff in FFS)

    L = [START, "", f"## Status — {date.today().isoformat()}", "",
         "<!-- Generated by scripts/10_status.py from the files on disk. "
         "Do not edit between the markers: run the script instead. -->", "",
         mermaid(stats, n_legs), ""]

    # ---- production progress -------------------------------------------------
    remaining_h = 0.0
    L += ["### RBFE production", "",
          f"Each edge is run {N_REPLICATES} times from independently generated "
          "velocities. The spread between those replicates, not the bootstrap "
          "error of any one of them, is the uncertainty reported below.", "",
          "| force field | runs done | running | pending | wall-clock used |",
          "|---|---|---|---|---|"]
    for ff in FFS:
        s = stats["by_ff"][ff]
        L.append(f"| `{ff}` | {s['done']} | {s['running']} | {s['pending']} "
                 f"| {s['hours']:.1f} h |")
    L += ["", f"**{done_total} / {n_legs} runs complete** "
              f"{bar(done_total, n_legs)} "
              f"({100 * done_total / n_legs:.1f}%), {hours_total:.1f} GPU-h spent",
          ""]

    if plan:
        L += ["| tier | edges | runs done | measured h/run | remaining |",
              "|---|---|---|---|---|"]
        for tier in sorted(stats["by_tier"]):
            t = stats["by_tier"][tier]
            mean, provenance = tier_mean_h(stats, tier)
            left = (t["total"] - t["done"]) * mean
            remaining_h += left
            L.append(f"| {tier} | {t['total'] // (len(FFS) * N_REPLICATES)} "
                     f"| {t['done']}/{t['total']} "
                     f"| {mean:.2f} h ({provenance}) | {left:.0f} h |")
        L += ["", f"Remaining at the current rate: **~{remaining_h:.0f} GPU-h "
                  f"(~{remaining_h / 24:.1f} GPU-days)**, which is "
                  f"~{remaining_h / 24 / N_GPUS:.1f} days of wall clock across "
                  f"the {N_GPUS} RTX 4090s.", ""]

    # ---- finished edges ------------------------------------------------------
    if stats["edges"]:
        L += ["<details>", "<summary><b>Edges with results "
              f"({len(stats['edges'])})</b> — BAR is the primary estimator; "
              "CGI is dropped wherever the KS test rejects Gaussian work "
              "distributions. ± is the replicate SD, which is only an "
              "uncertainty once all three have landed.</summary>", "",
              "| edge | FF | tier | reps | ddG BAR (kcal/mol) | worst BAR Conv "
              "| complex width ratio | wall | QC |",
              "|---|---|---|---|---|---|---|---|---|"]
        for key in sorted(stats["edges"]):
            s = stats["edges"][key]
            eid, ff = key.rsplit(":", 1)
            n = s.get("n_replicates", 0)
            ddg, sd = s.get("ddG_mean_kcal"), s.get("ddG_sd_kcal")
            if ddg is None:
                cell = "—"
            elif sd is None:
                cell = f"{ddg:+.3f} (1 rep)"
            else:
                cell = f"{ddg:+.3f} ± {sd:.3f}"
            worst = s.get("BAR_convergence_worst") or {}
            wv = worst.get("value")
            conv_cell = (f"{wv:+.2f} ({worst.get('leg', '?')})"
                         if wv is not None else "—")
            rng = s.get("complex_work_std_ratio_range")
            ratio_cell = (f"{rng[0]:.2f}" if rng and rng[0] == rng[1]
                          else f"{rng[0]:.2f}–{rng[1]:.2f}" if rng else "—")
            flags = s.get("flags") or []
            mark = f"{len(flags)} flag(s)" if flags else "clean"
            L.append(f"| `{eid}` | `{ff}` | {s.get('tier', '?')} "
                     f"| {n}/{N_REPLICATES} | {cell} "
                     f"| {conv_cell} | {ratio_cell} "
                     f"| {s.get('total_wall_hours', 0):.2f} h | {mark} |")
        L += ["", "</details>", ""]

    # ---- what is next --------------------------------------------------------
    todo = [label.replace("<br/>", " — ") for key, label, ev in STAGES
            if key != "prod" and ev and not (ROOT / ev).exists()]
    if todo:
        L += ["### Not started yet", ""] + [f"- {t}" for t in todo] + [""]
    L += ["<sub>Refresh with "
          "`.local/alchemi_env/bin/python scripts/10_status.py` — every number "
          "above is read from the run artifacts, never typed.</sub>", ""]
    L.append(END)
    return "\n".join(L)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--show", action="store_true",
                    help="print the block instead of writing README.md")
    args = ap.parse_args()

    plan = read_plan()
    if not plan:
        raise SystemExit("no production_plan.csv — run 08d first")
    block = render(plan, collect(plan))

    if args.show:
        print(block)
        return

    text = README.read_text()
    if START in text and END in text:
        text = re.sub(re.escape(START) + r".*?" + re.escape(END), lambda _: block,
                      text, flags=re.S)
    else:
        raise SystemExit(
            f"README.md has no {START} / {END} markers — add them where the "
            f"status block should go.")
    README.write_text(text)
    print(f"updated {README.relative_to(ROOT)} "
          f"({len(block.splitlines())} lines between the markers)")


if __name__ == "__main__":
    main()

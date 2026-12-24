#!/usr/bin/env python
"""
11 — Draw the forward and reverse work distributions of one run, to see how
much they overlap.

    scripts/11_plot_work_overlap.py --edge A_002__A_020 --ff gaff2 --rep 1
    scripts/11_plot_work_overlap.py --edge A_014__A_019 --ff gaff2 --rep 1 \
        --root outputs/pmx_runs --out /some/where.png

One panel per leg (complex, water). In each panel:

  forward   W(A->B), one value per switch, from work_fwd.dat
  reverse   -W(B->A), from work_rev.dat. pmx already writes it with the sign
            flipped, so the two are on one axis and Crooks says they cross at
            dG: where the two curves meet is where BAR gets its answer.
  shaded    the area under both smoothed curves, which is the overlap
            coefficient 09m reports (its KDE estimate). 1 = identical,
            0 = no shared region.
  dashed    BAR dG of the leg, read from results.txt.

The overlap numbers come from 09m's own overlap(), so this figure and STATUS.md
use one calculation. Work is in kJ/mol, as pmx writes it.
"""
from __future__ import annotations

import argparse
import importlib.util
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gaussian_kde

ROOT = Path(__file__).resolve().parents[1]
FWD, REV = "#257de0", "#f47230"          # validated categorical slots 1 and 2
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


m09 = _load("m09", ROOT / "scripts" / "09m_work_diagnostics.py")


def bar_dg(results: Path) -> tuple[float, float] | None:
    try:
        text = results.read_text()
    except OSError:
        return None
    dg = re.search(r"BAR: dG =\s*([-\d.]+)", text)
    err = re.search(r"BAR: Std Err \(bootstrap\)\s*=\s*([-\d.]+)", text)
    if not dg:
        return None
    return float(dg.group(1)), float(err.group(1)) if err else float("nan")


def draw_leg(ax, legdir: Path, leg: str) -> None:
    wf = np.array(m09.read_work(legdir / "work_fwd.dat"))
    wr = np.array(m09.read_work(legdir / "work_rev.dat"))
    bar = bar_dg(legdir / "results.txt")
    mid = (wf.mean() + wr.mean()) / 2
    ov = m09.overlap(list(wf), list(wr), bar[0] if bar else mid)

    lo, hi = min(wf.min(), wr.min()), max(wf.max(), wr.max())
    pad = 0.15 * (hi - lo)
    x = np.linspace(lo - pad, hi + pad, 2000)
    bins = np.linspace(lo, hi, 31)
    kf, kr = gaussian_kde(wf)(x), gaussian_kde(wr)(x)

    ax.hist(wf, bins=bins, density=True, color=FWD, alpha=0.25,
            edgecolor="white", linewidth=1)
    ax.hist(wr, bins=bins, density=True, color=REV, alpha=0.25,
            edgecolor="white", linewidth=1)
    ax.fill_between(x, np.minimum(kf, kr), color="#888888", alpha=0.35,
                    linewidth=0, label="overlap (shared area)")
    ax.plot(x, kf, color=FWD, lw=2,
            label=f"forward  W(A→B)   n={len(wf)}, mean {wf.mean():.1f}, SD {wf.std(ddof=1):.1f}")
    ax.plot(x, kr, color=REV, lw=2,
            label=f"reverse  −W(B→A)  n={len(wr)}, mean {wr.mean():.1f}, SD {wr.std(ddof=1):.1f}")
    if bar:
        ax.axvline(bar[0], color=INK, lw=1.2, ls="--",
                   label=f"BAR ΔG = {bar[0]:.2f} ± {bar[1]:.2f}")

    kde, gauss = ov.get("coefficient_kde"), ov.get("coefficient_gauss")
    note = (f"overlap  KDE {kde:.3f} · Gaussian {gauss:.3f} · histogram {ov['coefficient']:.3f}\n"
            f"forward below ΔG: {ov['fwd_below_dG']}/{ov['n_fwd']} · "
            f"reverse above ΔG: {ov['rev_above_dG']}/{ov['n_rev']} · "
            f"hysteresis {ov['hysteresis_kJ']:.1f} kJ/mol")
    ax.set_title(note, loc="left", color=INK2, fontsize=9, pad=6)
    ax.text(0.0, 1.14, f"{leg} leg", transform=ax.transAxes, ha="left",
            va="bottom", color=INK, fontsize=12, fontweight="bold")
    ax.set_xlabel("work (kJ/mol)", color=INK2)
    ax.set_ylabel("density", color=INK2)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")
    ax.tick_params(colors=INK2)
    ax.legend(frameon=False, fontsize=8.5, loc="upper right", labelcolor=INK)
    ax.set_ylim(0, max(kf.max(), kr.max(), *np.histogram(wf, bins, density=True)[0],
                     *np.histogram(wr, bins, density=True)[0]) * 1.6)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--edge", required=True)
    ap.add_argument("--ff", default="gaff2")
    ap.add_argument("--rep", type=int, default=1)
    ap.add_argument("--root", default=str(ROOT / "outputs" / "pmx_runs"),
                    help="tree holding <edge>/<ff>/r<n>; e.g. outputs/pmx_runs_earlier")
    ap.add_argument("--out", help="PNG path (default: inside the run directory)")
    o = ap.parse_args()

    run = Path(o.root) / o.edge / o.ff / f"r{o.rep}"
    legs = [l for l in ("complex", "water") if (run / l / "work_fwd.dat").exists()]
    if not legs:
        print(f"no work_fwd.dat under {run}")
        return 1
    fig, axes = plt.subplots(len(legs), 1, figsize=(9, 5.0 * len(legs)))
    axes = np.atleast_1d(axes)
    for ax, leg in zip(axes, legs):
        draw_leg(ax, run / leg, leg)
    fig.suptitle(f"{o.edge}  {o.ff}  r{o.rep} — forward / reverse work",
                 x=0.01, ha="left", color=INK, fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97), h_pad=3)
    out = Path(o.out) if o.out else run / "work_overlap.png"
    fig.savefig(out, dpi=130, facecolor="white")
    print(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

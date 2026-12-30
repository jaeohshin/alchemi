#!/usr/bin/env python
"""
11 — The figures that say what the campaign has produced so far.

    .local/alchemi_env/bin/python scripts/11_figures.py
    .local/alchemi_env/bin/python scripts/11_figures.py --only 2 4

WHY THESE FIGURES AND NOT THE USUAL ONES. The plots this field is known for --
cinnabar's predicted-against-experiment scatter, with RMSE, MUE and Kendall tau
-- cannot be drawn here. This is a blind challenge: the affinities are not
published until 2027-03-25, so there is nothing to plot a prediction against,
and any figure that implied otherwise would be a lie.

What is left is everything a calculation can say about itself, and it is more
than it sounds. A thermodynamic cycle must sum to zero whatever the force field
says; two force fields that disagree disagree for a reason; a non-equilibrium
switch leaves a work distribution whose overlap decides whether BAR has an
answer at all. Those are the figures here. They are the same ones used to argue
a protocol is sound in Gapsys 2020 (Chem Sci 11, 1140), Wang 2015 (JACS 137,
2695, where cycle closure is the headline self-consistency number) and Wan 2023
(JCTC 19, 7846, for the overlap).

  1  force fields against each other    one point per edge, gaff2 vs openff230
  2  cycle closure                      every triangle's sum, which must be 0
  3  work-distribution diagnostics      overlap against hysteresis, per leg
  4  the ranking                        per-compound dG from the network MLE
  5  the network, coloured by doubt     where in the map the disagreement is
  6  the noise floor                    what two runs of ONE force field do

Written as static images on purpose: they go in the method report and in
notes/, where there is no hover layer to fall back on, so every figure carries
its axis labels, its n, and direct labels on the points worth naming.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import statistics as st
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
OUT = ROOT / "outputs" / "figures"
FFS = ("gaff2", "openff230")

# Two series, validated as a pair for all-pairs use (CVD dE 26.6, normal 35.2).
# Orange sits below 3:1 on white, so it never carries meaning alone: every
# figure that uses it has a legend and, where points are named, direct labels.
C = {"gaff2": "#257de0", "openff230": "#f47230"}
GREY, INK, FAINT = "#666666", "#191919", "#efefef"
# Sequential blue, light -> dark, for magnitude; red for "this one is bad".
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac"]
BAD = "#dc3c3d"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def style() -> None:
    plt.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
        "axes.edgecolor": GREY, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": GREY, "ytick.color": GREY, "axes.linewidth": 0.8,
        "grid.color": FAINT, "grid.linewidth": 0.8, "legend.frameon": False,
        "axes.spines.top": False, "axes.spines.right": False,
    })


def recede(ax, grid: str = "both") -> None:
    ax.grid(True, axis=grid, zorder=0)
    ax.set_axisbelow(True)


def save(fig, name: str) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / name
    fig.savefig(p)
    plt.close(fig)
    print(f"  wrote {p.relative_to(ROOT)}")
    return p


# ------------------------------------------------------------------- data ---

def gather() -> dict:
    """Everything the figures need, read once from the files on disk."""
    s = _load("status10", SCRIPTS / "10_status.py")
    plan = s.read_plan()
    cfg = s.read_json(s.CFG / "status.json")
    stt = s.collect(plan, cfg, ask_queue=False)
    tier = {r["edge_id"]: r["tier"] for r in plan}
    charge_bridge = {r["edge_id"]: r["is_charge_bridge"] == "1" for r in plan}
    ends = {r["edge_id"]: (r["species_A"], r["species_B"]) for r in plan}
    return {"plan": plan, "st": stt, "tier": tier, "ends": ends,
            "bridge": charge_bridge,
            "n_scope": f"{stt['scope_done']}/{stt['scope_total']}"}


def both_ff(d: dict) -> dict[str, dict[str, float]]:
    """Edges that have a number in both force fields."""
    out: dict[str, dict[str, float]] = {}
    for (edge, ff), r in d["st"]["results"].items():
        if r["ddG_mean_kcal"] is not None:
            out.setdefault(edge, {})[ff] = r["ddG_mean_kcal"]
            out[edge][ff + "_err"] = r["ddG_err_kcal"] or 0.0
    return {e: v for e, v in out.items() if "gaff2" in v and "openff230" in v}


# --------------------------------------------------- 1. the force fields ---

def fig_forcefields(d: dict) -> None:
    """One point per edge. Two force fields are two independent answers to the
    same physical question, so the scatter around y = x is a lower bound on
    how wrong a single one of them can be -- the comparison Gapsys 2020 make
    when they average GAFF and CGenFF rather than choosing between them."""
    pairs = both_ff(d)
    x = np.array([v["gaff2"] for v in pairs.values()])
    y = np.array([v["openff230"] for v in pairs.values()])
    xe = np.array([v["gaff2_err"] for v in pairs.values()])
    ye = np.array([v["openff230_err"] for v in pairs.values()])
    names = list(pairs)
    diff = np.abs(x - y)

    fig, (ax, axh) = plt.subplots(
        1, 2, figsize=(10.2, 4.6), gridspec_kw={"width_ratios": [1.35, 1]})
    lim = max(abs(np.concatenate([x, y]))) * 1.22
    lo, hi = -lim, lim
    for band, shade in ((2.0, "#f7f7f7"), (1.0, FAINT)):
        ax.fill_between([lo, hi], [lo - band, hi - band], [lo + band, hi + band],
                        color=shade, lw=0, zorder=0)
    ax.plot([lo, hi], [lo, hi], color=GREY, lw=1, zorder=1)
    recede(ax)
    ax.errorbar(x, y, xerr=xe, yerr=ye, fmt="none", ecolor="#c9c9c9",
                elinewidth=0.7, zorder=2)
    ax.scatter(x, y, s=34, color=C["gaff2"], edgecolor="white", linewidth=0.7,
               zorder=3, label=f"edge ({len(x)} of 108)")
    worst = np.argsort(diff)[-4:]
    for i in worst:
        # Away from the y = x line, so the label never sits on the marker or
        # on the band edge: below-right when the point is below the line.
        dy = -11 if y[i] < x[i] else 11
        ax.annotate(names[i].replace("__", " to ").replace("A_", ""),
                    (x[i], y[i]), textcoords="offset points", xytext=(0, dy),
                    ha="center", va="top" if dy < 0 else "bottom",
                    fontsize=7, color=BAD)
    ax.scatter(x[worst], y[worst], s=34, facecolor="none", edgecolor=BAD,
               linewidth=1.4, zorder=4)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_xlabel("ΔΔG, GAFF2  (kcal/mol)")
    ax.set_ylabel("ΔΔG, OpenFF 2.3.0  (kcal/mol)")
    ax.set_title("The two force fields against each other", loc="left")
    ax.legend(loc="upper left", fontsize=8)
    ax.text(0.98, 0.04, "shaded: ±1 and ±2 kcal/mol", transform=ax.transAxes,
            ha="right", fontsize=7.5, color=GREY)

    bins = np.arange(0, max(diff.max(), 4.1) + 0.25, 0.25)
    axh.hist(diff, bins=bins, color=SEQ[3], edgecolor="white", linewidth=0.6)
    recede(axh, "y")
    top = axh.get_ylim()[1] * 1.14
    axh.set_ylim(0, top)
    for i, (v, lab) in enumerate(((st.median(diff), "median"),
                                  (float(np.mean(diff)), "mean"))):
        axh.axvline(v, color=INK, lw=1.2, ls="--")
        axh.annotate(f"{lab} {v:.2f}", (v, top * (0.96 - 0.09 * i)),
                     xytext=(5, 0), textcoords="offset points", fontsize=7.5,
                     va="top")
    axh.set_xlabel("|GAFF2 − OpenFF|  (kcal/mol)")
    axh.set_ylabel("edges")
    axh.set_title("How far apart they are", loc="left")
    under1 = int((diff < 1).sum())
    axh.text(0.97, 0.62,
             f"n = {len(diff)}\nunder 1.0: {under1} ({100*under1/len(diff):.0f}%)\n"
             f"under 2.0: {int((diff < 2).sum())}\nworst: {diff.max():.2f}",
             transform=axh.transAxes, ha="right", va="top", fontsize=8,
             linespacing=1.5)
    fig.suptitle(f"Replicate 1 of every edge · {d['n_scope']} runs finished",
                 x=0.012, ha="left", fontsize=8.5, color=GREY, y=1.02)
    save(fig, "fig1_force_fields.png")


# ------------------------------------------------------ 2. cycle closure ---

def fig_closure(d: dict) -> None:
    """A triangle of edges must sum to zero. It is the only check here that
    needs no experiment and no second method: the number is a property of the
    thermodynamic cycle, so whatever is left over is the calculation's own
    error. Wang 2015 report it this way for FEP+; Gapsys 2020 likewise."""
    cl = d["st"]["closures"]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.3), sharey=True)
    span = max((abs(c["sum"]) for c in cl), default=1.0)
    bins = np.arange(-math.ceil(span), math.ceil(span) + 0.5, 0.5)
    for ax, ff in zip(axes, FFS):
        v = [c["sum"] for c in cl if c["ff"] == ff]
        if not v:
            ax.text(0.5, 0.5, "no complete triangle yet", ha="center",
                    transform=ax.transAxes, color=GREY)
            ax.set_title(ff, loc="left")
            continue
        bad = [c["sum"] for c in cl if c["ff"] == ff and not c["closes"]]
        ok = [c["sum"] for c in cl if c["ff"] == ff and c["closes"]]
        recede(ax, "y")
        # Stacked, not overlaid: overlaying drew the "outside" bars on top of
        # the others, so a bin of 5 with 2 bad looked like 5 and 2 separately.
        ax.hist([ok, bad], bins=bins, stacked=True,
                color=[C[ff], "#f6c6c6"], edgecolor="white", linewidth=0.6,
                label=[f"closes within 2σ ({len(ok)})",
                       f"outside 2σ ({len(bad)})"])
        for patch in ax.containers[1]:
            patch.set_hatch("///")
            patch.set_edgecolor(BAD)
            patch.set_linewidth(0.8)
        ax.axvline(0, color=INK, lw=1.2)
        rms = math.sqrt(sum(x * x for x in v) / len(v))
        ax.set_title(f"{ff} — {len(v)} triangles", loc="left")
        ax.set_xlabel("sum around the triangle  (kcal/mol)")
        ax.legend(loc="upper left", fontsize=7.5)
        ax.text(0.97, 0.97,
                f"|sum| median {st.median([abs(x) for x in v]):.2f}\n"
                f"RMS {rms:.2f}\nworst {max(abs(x) for x in v):.2f}",
                transform=ax.transAxes, ha="right", va="top", fontsize=8,
                linespacing=1.5)
    axes[0].set_ylabel("triangles")
    fig.suptitle("Cycle closure — a triangle must sum to zero; what is left "
                 "over is error", x=0.012, ha="left", fontsize=10)
    fig.text(0.012, -0.03,
             "2σ uses each edge's own BAR error only. With one replicate that "
             "error does not include replicate-to-replicate spread, which on "
             "A_020__A_050 was ±1.72 kcal/mol, so 2σ here is a strict test.",
             fontsize=7.5, color=GREY)
    save(fig, "fig2_cycle_closure.png")


# ---------------------------------------------------- 3. the work itself ---

def fig_work(d: dict) -> None:
    """The non-equilibrium diagnostic. Each switch costs work; the forward and
    reverse distributions must overlap for BAR to have anything to estimate
    from, and the gap between their means is twice the dissipated work. A leg
    low in overlap and high in hysteresis is one BAR cannot rescue."""
    # Overlap PER LEG, computed here. 10_status keeps only the smaller of a
    # run's two legs, which cannot be paired with one leg's hysteresis: it
    # would put the water leg's number on the complex leg's point.
    w = _load("work09m", SCRIPTS / "09m_work_diagnostics.py")
    rows = []
    for r in d["st"]["done"]:
        legs = (r["summary"].get("legs") or {})
        for leg in ("complex", "water"):
            h = (legs.get(leg) or {}).get("hysteresis_kJ")
            if h is None:
                continue
            o = None
            f, rv = r["dir"] / leg / "work_fwd.dat", r["dir"] / leg / "work_rev.dat"
            if f.exists() and rv.exists():
                try:
                    wf, wr = w.read_work(f), w.read_work(rv)
                    if len(wf) >= 3 and len(wr) >= 3:
                        e = w.overlap(wf, wr,
                                      (sum(wf) / len(wf) + sum(wr) / len(wr)) / 2)
                        got = [e[k] for k in ("coefficient", "coefficient_kde",
                                              "coefficient_gauss")
                               if e.get(k) is not None]
                        o = max(got) if got else None
                except Exception:
                    o = None
            rows.append({"edge": r["edge"], "ff": r["ff"], "leg": leg,
                         "hyst": h / 4.184, "tier": d["tier"][r["edge"]], "ov": o})
    ov = [x for x in rows if x["ov"] is not None]

    fig, (ax, axb) = plt.subplots(
        1, 2, figsize=(10.4, 4.4), gridspec_kw={"width_ratios": [1.3, 1]})
    recede(ax)
    marks = {"complex": ("o", "protein complex"), "water": ("^", "water")}
    for leg, (m, lab) in marks.items():
        v = [x for x in ov if x["leg"] == leg]
        ax.scatter([x["hyst"] for x in v], [max(x["ov"], 1e-4) for x in v],
                   s=26, marker=m, color=C["gaff2"] if leg == "complex" else C["openff230"],
                   alpha=0.75, edgecolor="white", linewidth=0.5, label=lab)
    ax.set_yscale("log")
    ax.axhline(0.01, color=BAD, lw=1.1, ls="--")
    ax.annotate("overlap 0.01 — the warning line (CHARMM's BAR, via Wan 2023)",
                (0.985, 0.012), xycoords=("axes fraction", "data"), ha="right",
                va="bottom", fontsize=7.5, color=BAD,
                bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none"})
    below = sum(1 for x in ov if x["ov"] < 0.01)
    ax.annotate(f"{len(ov)} legs · {below} below the line "
                f"({100 * below / len(ov):.0f}%)",
                (0.02, 0.06), xycoords="axes fraction", ha="left",
                fontsize=8, color=GREY)
    ax.set_xlabel("hysteresis ⟨W_f⟩ − ⟨W_r⟩  (kcal/mol) — twice the dissipated work")
    ax.set_ylabel("overlap of the two work distributions")
    ax.set_title("Where BAR has something to work with", loc="left")
    ax.legend(loc="upper right", fontsize=8)

    order = ["A_standard", "B_extended", "C_heavy"]
    data = [[x["hyst"] for x in rows if x["tier"] == t] for t in order]
    recede(axb, "y")
    bp = axb.boxplot(data, patch_artist=True, widths=0.55,
                     medianprops={"color": INK, "linewidth": 1.4},
                     flierprops={"marker": ".", "markersize": 4,
                                 "markerfacecolor": GREY, "markeredgecolor": "none"})
    for patch, col in zip(bp["boxes"], (SEQ[2], SEQ[3], SEQ[5])):
        patch.set(facecolor=col, edgecolor=GREY, linewidth=0.8)
    for w in bp["whiskers"] + bp["caps"]:
        w.set(color=GREY, linewidth=0.8)
    axb.set_xticks(range(1, len(order) + 1))
    axb.set_xticklabels([f"{t.split('_')[0]}\n{len(v)} legs"
                         for t, v in zip(order, data)])
    axb.set_ylabel("hysteresis  (kcal/mol)")
    axb.set_title("Dissipation by sampling tier", loc="left")
    for i, v in enumerate(data, 1):
        if v:
            axb.annotate(f"{st.median(v):.1f}", (i, st.median(v)),
                         xytext=(0, 8), textcoords="offset points",
                         fontsize=8, ha="center", fontweight="bold",
                         bbox={"boxstyle": "round,pad=0.16", "fc": "white",
                               "ec": "none", "alpha": 0.9})
    axb.set_ylim(top=axb.get_ylim()[1] * 1.26)
    axb.annotate("the heavier tiers also get longer switches, so their\n"
                 "dissipation is not much above tier A's despite the\n"
                 "larger perturbations",
                 (0.5, 0.985), xycoords="axes fraction", ha="center", va="top",
                 fontsize=7.5, color=GREY, linespacing=1.4)
    fig.suptitle(f"{len(rows)} legs from {len(d['st']['done'])} finished runs",
                 x=0.012, ha="left", fontsize=8.5, color=GREY, y=1.02)
    save(fig, "fig3_work_distributions.png")


# -------------------------------------------------------- 4. the ranking ---

def fig_ranking(d: dict) -> None:
    """What the campaign is actually for, and whether the two force fields
    agree about it.

    Every edge at once, through cinnabar's maximum-likelihood estimate, gives
    one dG per species with an uncertainty that uses the whole network rather
    than one path through it. The challenge scores a RANKING, so the question
    that matters is not whether the two force fields give the same numbers --
    they will not -- but whether they put the compounds in the same order. The
    right-hand panel is that question, as a rank-against-rank plot with
    Kendall's tau and Spearman's rho, the two statistics this field reports."""
    sub = _load("sub09p", SCRIPTS / "09p_assemble_submission.py")
    mle: dict[str, tuple[dict, dict]] = {}
    for ff in FFS:
        edges = []
        for (edge, f), r in d["st"]["results"].items():
            if f != ff or r["ddG_mean_kcal"] is None:
                continue
            a, b = d["ends"][edge]
            edges.append((a, b, r["ddG_mean_kcal"], r["ddG_err_kcal"] or 0.05))
        try:
            dg, err, _ = sub.run_mle(edges)
        except SystemExit:
            continue
        mean = st.mean(dg.values())
        mle[ff] = ({k: v - mean for k, v in dg.items()}, err, len(edges))

    shared = sorted(set.intersection(*(set(m[0]) for m in mle.values()))) \
        if len(mle) == 2 else sorted(next(iter(mle.values()))[0]) if mle else []
    if not shared:
        print("    no MLE could be run yet; skipping")
        return

    fig = plt.figure(figsize=(10.4, 7.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.3, 1], wspace=0.18)
    ax = fig.add_subplot(gs[0, 0])
    axr = fig.add_subplot(gs[0, 1])

    # Ordered by the mean of the force fields that have a number, so the two
    # series are read against one shared order instead of two private ones.
    order = sorted(shared, key=lambda k: st.mean([mle[f][0][k] for f in mle]))
    y = np.arange(len(order))
    for ff, (dg, err, n_edges) in mle.items():
        off = 0.19 if ff == "openff230" else -0.19
        v = np.array([dg[k] for k in order])
        e = np.array([err[k] for k in order])
        ax.errorbar(v, y + off, xerr=e, fmt="none", ecolor="#d4d4d4",
                    elinewidth=1.0, zorder=2)
        ax.scatter(v, y + off, s=17,
                   marker="o" if ff == "gaff2" else "^", color=C[ff],
                   zorder=3, label=f"{ff}  ({n_edges} edges)")
    ax.set_yticks(y)
    ax.set_yticklabels([k.replace("A_", "") for k in order], fontsize=5.4)
    ax.set_ylim(-1.2, len(order) + 0.2)
    ax.invert_yaxis()
    recede(ax, "x")
    ax.set_xlabel("relative ΔG, centred on each force field's own mean  (kcal/mol)\n"
                  "← binds more tightly        binds less tightly →")
    ax.set_title(f"Every species, ordered by the two together "
                 f"({len(order)} shown)", loc="left")
    ax.legend(loc="upper right", fontsize=8)
    lo, hi = ax.get_xlim()
    ax.set_xlim(lo, hi + (hi - lo) * 0.04)


    if len(mle) == 2:
        from scipy import stats as sps
        a = np.array([mle["gaff2"][0][k] for k in order])
        b = np.array([mle["openff230"][0][k] for k in order])
        ra, rb = sps.rankdata(a), sps.rankdata(b)
        tau = sps.kendalltau(a, b)
        rho = sps.spearmanr(a, b)
        recede(axr)
        n = len(order)
        axr.plot([0.5, n + 0.5], [0.5, n + 0.5], color=GREY, lw=1, zorder=1)
        for band in (5, 10):
            axr.fill_between([0.5, n + 0.5], [0.5 - band, n + 0.5 - band],
                             [0.5 + band, n + 0.5 + band],
                             color="#f7f7f7" if band == 10 else FAINT,
                             lw=0, zorder=0)
        moved = np.abs(ra - rb)
        axr.scatter(ra, rb, s=30, color=C["gaff2"], edgecolor="white",
                    linewidth=0.6, zorder=3)
        far = np.argsort(moved)[-4:]
        axr.scatter(ra[far], rb[far], s=30, facecolor="none", edgecolor=BAD,
                    linewidth=1.4, zorder=4)
        for i in far:
            right_side = (ra[i] < n * 0.25) if rb[i] > ra[i] else (ra[i] < n * 0.82)
            dx = 7 if right_side else -7
            axr.annotate(order[i].replace("A_", ""), (ra[i], rb[i]),
                         textcoords="offset points", xytext=(dx, 0),
                         ha="left" if right_side else "right", va="center",
                         fontsize=7.5, color=BAD, fontweight="bold")
        axr.set_xlim(0.5, n + 0.5); axr.set_ylim(0.5, n + 0.5)
        axr.set_aspect("equal")
        axr.set_xlabel("rank in GAFF2  (1 = tightest)")
        axr.set_ylabel("rank in OpenFF 2.3.0")
        axr.set_title("Do they rank them the same way?", loc="left")
        # Under the panel, where nothing competes with it.
        axr.annotate(f"Kendall τ = {tau.statistic:.2f}      "
                     f"Spearman ρ = {rho.statistic:.2f}\n"
                     f"median rank move {st.median(moved):.0f} of {n}, "
                     f"worst {int(moved.max())}\n"
                     f"shaded: within 5 and 10 places",
                     (0.5, -0.16), xycoords="axes fraction", ha="center",
                     va="top", fontsize=9, linespacing=1.7)

    fig.suptitle("The ranking the challenge asks for, from the whole network "
                 "at once (cinnabar MLE)", x=0.012, ha="left", fontsize=10)
    fig.text(0.012, 0.005,
             "Species, not compounds: a racemate's two enantiomers and a "
             "compound's two charge states are combined only in the submission "
             "(09p). One replicate per edge, so the error bars carry BAR error "
             "and network redundancy, not replicate spread. The zero of each "
             "force field is arbitrary — only the order is a prediction.",
             fontsize=7.5, color=GREY)
    save(fig, "fig4_ranking.png")


# -------------------------------------------------------- 5. the network ---

def fig_network(d: dict) -> None:
    """The map, with the doubt drawn on it. A network figure that shows only
    topology says nothing a table does not; what is worth seeing is WHERE the
    disagreement sits -- whether the bad edges are scattered or all around one
    compound, which decides whether more replicates or a different route is
    the answer."""
    pairs = both_ff(d)
    g = nx.Graph()
    for edge, (a, b) in d["ends"].items():
        g.add_edge(a, b, edge=edge)
    pos = nx.kamada_kawai_layout(g)
    fig, ax = plt.subplots(figsize=(11, 8.6))
    ax.set_axis_off()

    diffs = {e: abs(v["gaff2"] - v["openff230"]) for e, v in pairs.items()}
    vmax = 2.5
    done, missing = [], []
    for a, b, data in g.edges(data=True):
        (done if data["edge"] in diffs else missing).append((a, b))
    nx.draw_networkx_edges(g, pos, edgelist=missing, edge_color="#dcdcdc",
                           width=1.0, style=(0, (2, 2)), ax=ax)
    # One hue, light to dark, because the quantity is a magnitude. The status
    # red is kept for the edges actually over the line, so a colour never has
    # to carry both "how big" and "too big".
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("doubt", SEQ)
    flag = 2.5
    mild = [(a, b) for a, b in done if diffs[g[a][b]["edge"]] < flag]
    loud = [(a, b) for a, b in done if diffs[g[a][b]["edge"]] >= flag]
    vals = [min(diffs[g[a][b]["edge"]], vmax) / vmax for a, b in mild]
    nx.draw_networkx_edges(g, pos, edgelist=mild,
                           edge_color=[cmap(v) for v in vals],
                           width=[1.3 + 2.2 * v for v in vals], ax=ax)
    nx.draw_networkx_edges(g, pos, edgelist=loud, edge_color=BAD, width=3.4, ax=ax)
    bridges = [(a, b) for a, b, dd in g.edges(data=True) if d["bridge"][dd["edge"]]]
    nx.draw_networkx_edges(g, pos, edgelist=bridges, edge_color="none",
                           width=0, ax=ax)
    for a, b in bridges:
        (x0, y0), (x1, y1) = pos[a], pos[b]
        ax.plot([x0, x1], [y0, y1], color="#6a4ce2", lw=1.1, ls=":", zorder=1)
    nx.draw_networkx_nodes(g, pos, node_color="white", edgecolors=GREY,
                           linewidths=0.8, node_size=230, ax=ax)
    nx.draw_networkx_labels(g, pos, labels={n: n.replace("A_", "") for n in g},
                            font_size=5.6, ax=ax)
    for a, b in loud:
        e = g[a][b]["edge"]
        # A third of the way along, not the midpoint: midpoints of short edges
        # land on a node label.
        x, y = pos[a] + (pos[b] - pos[a]) * 0.38
        ax.annotate(f"{diffs[e]:.1f}", (x, y), fontsize=7.5, color=BAD,
                    ha="center", va="center", fontweight="bold",
                    bbox={"boxstyle": "round,pad=0.14", "fc": "white",
                          "ec": BAD, "lw": 0.6})
    sm = plt.cm.ScalarMappable(cmap=cmap,
                               norm=matplotlib.colors.Normalize(0, vmax))
    cb = fig.colorbar(sm, ax=ax, fraction=0.028, pad=0.01, extend="max")
    cb.cmap.set_over(BAD)
    cb.set_label("|GAFF2 − OpenFF|  (kcal/mol)", fontsize=8.5)
    cb.ax.tick_params(labelsize=7.5)
    cb.outline.set_visible(False)
    ax.plot([], [], color=BAD, lw=3.4,
            label=f"{flag:g} kcal/mol apart or more ({len(loud)})")
    ax.plot([], [], color="#dcdcdc", ls=(0, (2, 2)), lw=1,
            label=f"not finished in both force fields ({len(missing)})")
    ax.plot([], [], color="#6a4ce2", ls=":", lw=1.1, label="charge bridge")
    ax.legend(loc="lower left", fontsize=8,
              bbox_to_anchor=(-0.02, -0.06))
    ax.set_title("Where the two force fields disagree, drawn on the "
                 "perturbation network", loc="left", fontsize=10)
    fig.text(0.012, 0.012,
             f"{len(g)} species, {g.number_of_edges()} edges. Edge colour and "
             f"width: how far the two force fields are apart on that edge; "
             f"numbers shown above 2.5 kcal/mol.",
             fontsize=7.5, color=GREY)
    save(fig, "fig5_network_doubt.png")

# ------------------------------------------- 6. is the ranking even real? ---

def fig_noise(d: dict) -> None:
    """Figure 4 says the two force fields rank the compounds differently.
    This figure asks whether that means anything yet.

    The test: take one force field's own MLE as the truth, regenerate its
    edges from it, add to each edge the noise that its own cycle closure says
    it carries (var(triangle sum) = 3 sigma^2), and run the MLE twice, each
    with its own draw. Those two rankings come from the SAME force field, so
    any disagreement between them is noise and nothing else. If the measured
    gaff2-against-openff tau sits inside that distribution, the campaign
    cannot yet tell the two force fields apart -- what it is measuring is its
    own scatter. The second panel is the same null at sigma/sqrt(n): what
    replicates would buy, IF the error averages down, which is an upper bound
    (anything systematic stays)."""
    from scipy import stats as sps
    sub = _load("sub09p_n", SCRIPTS / "09p_assemble_submission.py")
    rng = np.random.default_rng(20261229)
    cl = d["st"]["closures"]

    def edges_of(ff):
        out = []
        for (e, f), r in d["st"]["results"].items():
            if f != ff or r["ddG_mean_kcal"] is None:
                continue
            a, b = d["ends"][e]
            out.append([a, b, r["ddG_mean_kcal"], r["ddG_err_kcal"] or 0.05])
        return out

    sig, base = {}, {}
    for ff in FFS:
        v = [c["sum"] for c in cl if c["ff"] == ff]
        if len(v) < 3 or not edges_of(ff):
            continue
        sig[ff] = math.sqrt(sum(x * x for x in v) / len(v)) / math.sqrt(3)
        base[ff] = sub.run_mle(edges_of(ff))[0]
    if len(base) < 2:
        print("    need both force fields; skipping")
        return
    shared = sorted(set.intersection(*(set(v) for v in base.values())))
    obs = sps.kendalltau([base["gaff2"][k] for k in shared],
                         [base["openff230"][k] for k in shared]).statistic

    def null(ff, n_rep, draws):
        dg, s = base[ff], sig[ff] / math.sqrt(n_rep)
        truth = [[a, b, dg[b] - dg[a], e] for a, b, _, e in edges_of(ff)]
        out = []
        for _ in range(draws):
            two = [sub.run_mle([[a, b, x + rng.normal(0, s), e]
                                for a, b, x, e in truth])[0] for _ in range(2)]
            ks = [k for k in shared if k in two[0] and k in two[1]]
            out.append(sps.kendalltau([two[0][k] for k in ks],
                                      [two[1][k] for k in ks]).statistic)
        return np.array(out)

    fig, (ax, axr) = plt.subplots(
        1, 2, figsize=(10.4, 4.2), gridspec_kw={"width_ratios": [1.3, 1]})
    bins = np.arange(0.0, 1.0, 0.04)
    recede(ax, "y")
    for ff in FFS:
        t = null(ff, 1, 60)
        # Outlines, not two translucent fills: overlaid fills made a third
        # colour that belongs to neither force field.
        ax.hist(t, bins=bins, color=C[ff], alpha=0.16)
        ax.hist(t, bins=bins, histtype="step", color=C[ff], linewidth=1.8,
                label=f"{ff} against itself, σ = {sig[ff]:.2f}  "
                      f"(median {np.median(t):.2f})")
        sig[ff + "_p"] = (t <= obs).mean()
    top = ax.get_ylim()[1] * 1.35
    ax.set_ylim(0, top)
    ax.axvline(obs, color=BAD, lw=1.6)
    put_right = obs >= 0.45
    ax.annotate(f"measured,\nGAFF2 vs OpenFF:\nτ = {obs:.2f}",
                (obs, top * (0.86 if put_right else 0.60)),
                xytext=(8 if put_right else -8, 0), textcoords="offset points",
                color=BAD, fontsize=8.5, va="top",
                ha="left" if put_right else "right", linespacing=1.45)
    ps = sorted(sig[ff + "_p"] for ff in FFS)
    p_lo, p_hi = round(ps[0] * 100), round(ps[-1] * 100)
    p_txt = f"{p_lo}%" if p_lo == p_hi else f"{p_lo}–{p_hi}%"
    ax.annotate(f"noise alone lands this low\nin {p_txt} of draws",
                (0.985, 0.56), xycoords="axes fraction", ha="right", va="top",
                fontsize=8, color=GREY, linespacing=1.6)
    ax.set_xlim(0, 1)
    ax.set_xlabel("Kendall τ between two rankings")
    ax.set_ylabel("draws")
    ax.set_title("Two measurements of ONE force field disagree this much",
                 loc="left")
    ax.legend(loc="upper left", fontsize=7.5)

    reps = (1, 2, 3, 5)
    recede(axr, "y")
    for ff in FFS:
        med, lo5, hi95 = [], [], []
        for n_rep in reps:
            t = null(ff, n_rep, 40)
            med.append(np.median(t))
            lo5.append(np.percentile(t, 5)); hi95.append(np.percentile(t, 95))
        axr.fill_between(reps, lo5, hi95, color=C[ff], alpha=0.16, lw=0)
        axr.plot(reps, med, color=C[ff], lw=2, marker="o" if ff == "gaff2" else "^",
                 ms=6, label=ff)
    axr.axhline(obs, color=BAD, lw=1.2, ls="--")
    axr.annotate("where the measurement is now", (5.08, obs),
                 xytext=(0, -10), textcoords="offset points", ha="right",
                 va="top", fontsize=7.5, color=BAD)
    axr.set_xticks(reps)
    axr.set_xlim(0.7, 5.3)
    axr.set_ylim(0, 1)
    axr.set_xlabel("replicates per edge")
    axr.set_ylabel("τ the noise alone allows")
    axr.set_title("What replicates would buy (upper bound)", loc="left")
    axr.legend(loc="lower right", fontsize=8)

    fig.suptitle("The ranking is noise-limited: how much of figure 4's "
                 "disagreement is the measurement itself", x=0.012, ha="left",
                 fontsize=10)
    fig.text(0.012, -0.03,
             "σ per edge comes from each force field's own cycle closure, "
             "which measures statistical and sampling error together. The "
             "σ/√n curve assumes all of it averages down; anything systematic "
             "— force field, protonation, a wrong pose — does not, so the "
             "right-hand panel is a ceiling, not a forecast.",
             fontsize=7.5, color=GREY)
    save(fig, "fig6_noise_floor.png")


FIGURES = {1: fig_forcefields, 2: fig_closure, 3: fig_work,
           4: fig_ranking, 5: fig_network, 6: fig_noise}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--only", nargs="+", type=int, choices=sorted(FIGURES),
                    help="draw only these figures")
    a = ap.parse_args()
    style()
    print("reading the runs on disk ...")
    d = gather()
    print(f"  {d['n_scope']} runs of the current pass finished")
    for n in (a.only or sorted(FIGURES)):
        print(f"figure {n}: {FIGURES[n].__name__}")
        FIGURES[n](d)


if __name__ == "__main__":
    main()

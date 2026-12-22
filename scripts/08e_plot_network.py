#!/usr/bin/env python
"""
08e — Render the perturbation network for the method report.

Nodes are coloured by charge island (+1 / +2) and outlined when they are auxiliary
bridge species rather than scored challenge compounds. Edges are coloured by
sampling tier, with the charge bridges drawn heavy so the two islands and the
links between them are legible at a glance.

Outputs
  outputs/network/network.png / .svg
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent.parent
NET_DIR = ROOT / "outputs" / "network"

TIER_STYLE = {
    "A_standard": ("#9aa5b1", 0.9, "-"),
    "B_extended": ("#2f6f9f", 1.5, "-"),
    "C_heavy": ("#c2410c", 2.1, "-"),
}
Q_FILL = {1: "#dce9f5", 2: "#f8d9c4"}


def main() -> None:
    plan = {r["edge_id"]: r for r in csv.DictReader((NET_DIR / "production_plan.csv").open())}
    rg = {r["species_id"]: r for r in csv.DictReader((NET_DIR / "rgroups_55.csv").open())}

    g = nx.Graph()
    for eid, r in plan.items():
        g.add_edge(r["species_A"], r["species_B"], eid=eid, tier=r["tier"],
                   bridge=int(r["is_charge_bridge"]))

    # Kamada-Kawai keeps the congeneric sub-series visually clustered
    pos = nx.kamada_kawai_layout(g)

    fig, ax = plt.subplots(figsize=(17, 13))
    for tier, (color, width, style) in TIER_STYLE.items():
        es = [(u, v) for u, v, d in g.edges(data=True) if d["tier"] == tier and not d["bridge"]]
        nx.draw_networkx_edges(g, pos, edgelist=es, edge_color=color, width=width,
                               style=style, alpha=0.75, ax=ax)
    bridges = [(u, v) for u, v, d in g.edges(data=True) if d["bridge"]]
    nx.draw_networkx_edges(g, pos, edgelist=bridges, edge_color="#7c3aed", width=3.4,
                           alpha=0.95, ax=ax)

    for q in (1, 2):
        nodes = [n for n in g if int(rg[n]["net_charge"]) == q]
        aux = [n for n in nodes if rg[n]["role"] not in ("primary", "racemate_R", "racemate_S")]
        main_nodes = [n for n in nodes if n not in aux]
        nx.draw_networkx_nodes(g, pos, nodelist=main_nodes, node_color=Q_FILL[q],
                               edgecolors="#334155", linewidths=1.0, node_size=560, ax=ax)
        nx.draw_networkx_nodes(g, pos, nodelist=aux, node_color=Q_FILL[q],
                               edgecolors="#7c3aed", linewidths=2.6, node_size=640,
                               node_shape="s", ax=ax)
    nx.draw_networkx_labels(g, pos, font_size=6.4, ax=ax,
                            labels={n: n.replace("A_", "") for n in g})

    n_edges = g.number_of_edges()
    cyc = n_edges - g.number_of_nodes() + 1
    ax.set_title(
        f"DENV-2 NS2B-NS3 RBFE perturbation network — {g.number_of_nodes()} species, "
        f"{n_edges} edges, {cyc} independent cycles\n"
        "circles = scored compounds, squares = auxiliary bridge species; "
        "blue fill = +1 island, orange fill = +2 island",
        fontsize=12,
    )
    ax.legend(
        handles=[
            Line2D([], [], color="#9aa5b1", lw=1.2, label="tier A — 80 x 50 ps"),
            Line2D([], [], color="#2f6f9f", lw=1.8, label="tier B — 100 x 100 ps"),
            Line2D([], [], color="#c2410c", lw=2.4, label="tier C — 120 x 200 ps"),
            Line2D([], [], color="#7c3aed", lw=3.4, label="charge bridge (co-alchemical ion)"),
        ],
        loc="lower left", fontsize=10, frameon=True,
    )
    ax.axis("off")
    fig.tight_layout()
    for ext in ("png", "svg"):
        fig.savefig(NET_DIR / f"network.{ext}", dpi=190, bbox_inches="tight")
    print(f"wrote {(NET_DIR / 'network.png').relative_to(ROOT)} and .svg")


if __name__ == "__main__":
    main()

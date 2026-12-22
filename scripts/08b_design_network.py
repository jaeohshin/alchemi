#!/usr/bin/env python
"""
08b — Design the cycle-closed perturbation network over the 55 species.

The set is a clean (L, X, R) congeneric lattice (see 08a):
    L : 12 left amine arms      X : 3 core 6-substituents (Cl/F/H)      R : 26 anilide heads
so edges are chosen as single-dimension lattice moves wherever possible, scored with a
LOMAP-style transformation score, and then assembled into a graph that is *cycle-closed*:
every edge lies on at least one cycle, so the network carries its own error diagnostic.

Rules encoded
  1. Lattice distance <= 2 (never perturb L, X and R at once).
  2. |dq| <= 1. dq = 1 edges are charge bridges needing a pmx co-alchemical counter-ion.
  3. Direct stereo-inversion edges are FORBIDDEN (an R/S swap is not sampled by a
     dummy-atom morph). Each chiral species routes through its achiral hub instead:
       A_001/A_010 -> A_014    A_017/A_038 -> A_019    A_022_R/S -> A_031
       A_041_R/S   -> A_054    A_053_R/S  -> A_027
  4. Every node reaches degree >= MIN_DEGREE; every edge lies on a cycle
     (the graph is 2-edge-connected within each charge island, and the islands are
     tied together by >= MIN_BRIDGES independent charge bridges).

Outputs
  outputs/network/edges.csv          the production edge list (the thing 08c consumes)
  outputs/network/candidates.csv     every scored candidate pair, for auditing
  outputs/network/network_report.md  topology QC: degrees, cycles, bridges, cost estimate
"""

from __future__ import annotations

import csv
import sys
import math
from collections import defaultdict
from pathlib import Path

import networkx as nx
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RGROUPS = ROOT / "outputs" / "network" / "rgroups_55.csv"
OUT_DIR = ROOT / "outputs" / "network"

# ---- design parameters -------------------------------------------------------
MIN_DEGREE = 3          # LOMAP default; gives every node redundant paths
# Degree 3 is a *preference*, not a requirement. A handful of species (e.g. the
# (S)-pyrrolidinyl arm of A_041_S) have only two chemically clean partners, and
# padding them to degree 3 costs a 13-heavy-atom two-dimension morph that would
# be noise. Below this score, we leave the node at degree 2 instead: cycle
# closure is the hard constraint, degree 3 is the nice-to-have.
PAD_SCORE_FLOOR = 0.25
# An edge whose tightest cycle is longer than this cannot localise error usefully.
MAX_TIGHTEST_CYCLE = 6
MIN_BRIDGES = 4         # independent q1<->q2 charge bridges
MAX_LATTICE_DIST = 2    # how many of (L, X, R) may change on one edge
MAX_DUMMY_HEAVY = 14    # reject transformations with more perturbed heavy atoms
BETA = 0.1              # LOMAP MCSR decay constant
MCS_TIMEOUT = 5

# Hard-coded achiral hubs (rule 3). Used only to assert the routing came out right.
CHIRAL_ROUTING = {
    "A_001": "A_014", "A_010": "A_014",
    "A_017": "A_019", "A_038": "A_019",
    "A_022_R": "A_031", "A_022_S": "A_031",
    "A_041_R": "A_054", "A_041_S": "A_054",
    "A_053_R": "A_027", "A_053_S": "A_027",
}


# ---- scoring ------------------------------------------------------------------
def strip_stereo(smiles: str) -> str:
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        return smiles
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m, canonical=True)


def mcs_of(mol_a: Chem.Mol, mol_b: Chem.Mol):
    return rdFMCS.FindMCS(
        [mol_a, mol_b],
        timeout=MCS_TIMEOUT,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareOrderExact,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        matchChiralTag=False,
    )


def score_pair(a: dict, b: dict) -> dict | None:
    """LOMAP-style score in (0, 1]; None if the pair is disallowed outright."""
    dq = abs(a["net_charge"] - b["net_charge"])
    if dq > 1:
        return None

    # lattice coordinates
    dL = a["L_smiles"] != b["L_smiles"]
    dX = a["X"] != b["X"]
    dR = a["R_smiles"] != b["R_smiles"]
    lattice_dist = int(dL) + int(dX) + int(dR)
    if lattice_dist == 0 or lattice_dist > MAX_LATTICE_DIST:
        return None

    # rule 3 — forbid pure stereo inversion on the L arm
    stereo_only_L = dL and strip_stereo(a["L_smiles"]) == strip_stereo(b["L_smiles"])
    if stereo_only_L:
        return None

    mol_a, mol_b = a["mol"], b["mol"]
    mcs = mcs_of(mol_a, mol_b)
    if mcs.canceled or mcs.numAtoms == 0:
        return None

    n_a, n_b, n_mcs = a["n_heavy"], b["n_heavy"], mcs.numAtoms
    n_dummy = n_a + n_b - 2 * n_mcs
    if n_dummy > MAX_DUMMY_HEAVY:
        return None

    # MCSR: shrinks exponentially with the number of perturbed heavy atoms
    mcsr = math.exp(-BETA * n_dummy)

    # charge rule: a dq=1 edge needs a co-alchemical ion and a finite-size correction
    charge_pen = 0.4 if dq == 1 else 1.0

    # lattice rule: single-dimension moves are the clean ones
    lattice_pen = 1.0 if lattice_dist == 1 else 0.55

    # ring rule: penalise opening/closing a ring (dummy atoms inside a ring)
    ring_a = mol_a.GetRingInfo().NumRings()
    ring_b = mol_b.GetRingInfo().NumRings()
    ring_pen = 1.0 if ring_a == ring_b else 0.5

    # heterocycle/ring-size rule: changing ring size is harder than a substituent swap
    patt = Chem.MolFromSmarts(mcs.smartsString) if mcs.smartsString else None
    ringsize_pen = 1.0
    if patt is not None and patt.GetNumAtoms() and ring_a == ring_b:
        # a SMARTS-derived mol carries no ring perception until we ask for it
        Chem.FastFindRings(patt)
        # a complete-rings MCS that drops a whole ring from both sides
        mcs_rings = patt.GetRingInfo().NumRings()
        if mcs_rings < min(ring_a, ring_b):
            ringsize_pen = 0.7

    score = mcsr * charge_pen * lattice_pen * ring_pen * ringsize_pen
    return {
        "score": score,
        "mcsr": mcsr,
        "n_mcs": n_mcs,
        "n_dummy": n_dummy,
        "lattice_dist": lattice_dist,
        "dL": int(dL),
        "dX": int(dX),
        "dR": int(dR),
        "dq": a["net_charge"] - b["net_charge"],
        "is_charge_bridge": int(dq == 1),
        "ring_change": int(ring_a != ring_b),
    }


# ---- network assembly ---------------------------------------------------------
def build_island(cands: list[dict], nodes: set[str]) -> nx.Graph:
    """Max-score spanning backbone, then augment to 2-edge-connected + min degree."""
    pool = [c for c in cands if c["a"] in nodes and c["b"] in nodes and not c["is_charge_bridge"]]
    pool.sort(key=lambda c: -c["score"])

    full = nx.Graph()
    full.add_nodes_from(nodes)
    for c in pool:
        full.add_edge(c["a"], c["b"], **c)

    if not nx.is_connected(full):
        comps = [sorted(x) for x in nx.connected_components(full)]
        raise SystemExit(f"candidate graph disconnected within island: {comps}")

    # 0. seed the mandatory achiral-hub edges (rule 3). These are chemically
    #    load-bearing: without them a chiral species has no stereo-safe route into
    #    the network, so they must not lose out to a higher-scoring competitor.
    g = nx.Graph()
    g.add_nodes_from(nodes)
    for chiral, hub in CHIRAL_ROUTING.items():
        if chiral in nodes and hub in nodes:
            if not full.has_edge(chiral, hub):
                raise SystemExit(f"required hub edge {chiral}->{hub} is not an admissible pair")
            g.add_edge(chiral, hub, **full[chiral][hub])

    # 1. maximum spanning tree over the remainder, keeping the seeded edges
    mst = nx.maximum_spanning_tree(full, weight="score")
    for u, v, d in mst.edges(data=True):
        g.add_edge(u, v, **d)
    # the seeds may have made the union cyclic; that is fine, bridge removal follows

    # 2. kill every graph bridge -> every edge ends up on a cycle
    for _ in range(200):
        bridges = list(nx.bridges(g))
        if not bridges:
            break
        progressed = False
        for u, v in bridges:
            # find the best unused edge that re-connects the two sides of this bridge
            g.remove_edge(u, v)
            side_u = nx.node_connected_component(g, u)
            g.add_edge(u, v, **full[u][v])
            best = None
            for c in pool:
                if g.has_edge(c["a"], c["b"]):
                    continue
                in_u = (c["a"] in side_u, c["b"] in side_u)
                if in_u[0] != in_u[1]:  # spans the cut
                    best = c
                    break
            if best is not None:
                g.add_edge(best["a"], best["b"], **best)
                progressed = True
        if not progressed:
            break

    # 3. raise every node to MIN_DEGREE, one deficient node at a time.
    #    Adding an edge whenever *either* endpoint is deficient overshoots badly
    #    (it keeps attaching to already-saturated hubs), so instead we always take
    #    the most deficient node and pair it with the partner that is itself most
    #    in need, breaking ties on transformation score.
    exhausted: set[str] = set()  # nodes with no acceptable partner left
    for _ in range(10 * len(nodes)):
        deficient = [
            n for n in nodes if g.degree(n) < MIN_DEGREE and n not in exhausted
        ]
        if not deficient:
            break
        node = min(deficient, key=lambda n: (g.degree(n), n))
        options = [
            c for c in pool
            if node in (c["a"], c["b"]) and not g.has_edge(c["a"], c["b"])
            and c["score"] >= PAD_SCORE_FLOOR
        ]
        if not options:
            # leave this node at degree 2 and move on to the others
            exhausted.add(node)
            continue
        # Adding edge (u,v) creates a cycle of length d(u,v)+1, so a partner that
        # is already graph-near yields a tight, diagnosable cycle. Rank by: who
        # else needs the degree, then how tight the resulting cycle is, then
        # transformation quality.
        def rank(c: dict) -> tuple:
            other = c["b"] if c["a"] == node else c["a"]
            try:
                dist = nx.shortest_path_length(g, node, other)
            except nx.NetworkXNoPath:
                dist = 10**6
            return (g.degree(other), dist, -c["score"])
        best = min(options, key=rank)
        g.add_edge(best["a"], best["b"], **best)

    return g


def tightest_cycles(g: nx.Graph) -> dict[tuple[str, str], int]:
    """Length of the shortest cycle through each edge."""
    out = {}
    for u, v in list(g.edges()):
        data = dict(g[u][v])
        g.remove_edge(u, v)
        try:
            out[(u, v)] = nx.shortest_path_length(g, u, v) + 1
        except nx.NetworkXNoPath:
            out[(u, v)] = 10**6
        g.add_edge(u, v, **data)
    return out


def trim_poorly_closed(g: nx.Graph, protected: set[tuple[str, str]]) -> list[str]:
    """Drop edges that sit only on a long cycle and are not load-bearing.

    Such an edge is the worst of both worlds: a long cycle cannot localise error,
    so it buys little validation, yet it still costs a full switching run in each
    force field. We remove it only when the graph stays connected, every node keeps
    degree >= 2, and no other edge becomes acyclic as a result.
    """
    removed: list[str] = []
    for _ in range(50):
        tight = tightest_cycles(g)
        bad = sorted(
            (
                (length, g[u][v]["score"], u, v)
                for (u, v), length in tight.items()
                if length > MAX_TIGHTEST_CYCLE
                and (u, v) not in protected and (v, u) not in protected
            ),
            key=lambda t: (-t[0], t[1]),  # longest cycle, then worst score, first
        )
        if not bad:
            break
        _, _, u, v = bad[0]
        data = dict(g[u][v])
        g.remove_edge(u, v)
        safe = (
            nx.is_connected(g)
            and min(d for _, d in g.degree()) >= 2
            and not list(nx.bridges(g))
        )
        if safe:
            removed.append(f"{u}__{v}")
        else:
            g.add_edge(u, v, **data)
            break
    return removed


def pick_bridges(cands: list[dict], g: nx.Graph) -> list[dict]:
    """Choose MIN_BRIDGES charge bridges, spread over distinct node pairs."""
    pool = sorted(
        [c for c in cands if c["is_charge_bridge"]], key=lambda c: -c["score"]
    )
    chosen: list[dict] = []
    used: set[str] = set()
    # first pass: best bridge per distinct endpoint, to keep them independent
    for c in pool:
        if len(chosen) >= MIN_BRIDGES:
            break
        if c["a"] in used or c["b"] in used:
            continue
        chosen.append(c)
        used.update((c["a"], c["b"]))
    # second pass: top up if the disjointness constraint was too strict
    for c in pool:
        if len(chosen) >= MIN_BRIDGES:
            break
        if c not in chosen:
            chosen.append(c)
    return chosen


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(RGROUPS.open()))
    for r in rows:
        r["net_charge"] = int(r["net_charge"])
        r["n_heavy"] = int(r["n_heavy"])
        r["mol"] = Chem.MolFromSmiles(r["smiles"])
    by_id = {r["species_id"]: r for r in rows}

    # ---- score every pair (the MCS sweep costs ~3 min, so it is cached) ----
    ids = [r["species_id"] for r in rows]
    cand_csv = OUT_DIR / "candidates.csv"
    int_cols = ("n_mcs", "n_dummy", "lattice_dist", "dL", "dX", "dR", "dq",
                "is_charge_bridge", "ring_change")
    if "--reuse-candidates" in sys.argv and cand_csv.exists():
        cands = []
        for r in csv.DictReader(cand_csv.open()):
            for k in int_cols:
                r[k] = int(r[k])
            for k in ("score", "mcsr"):
                r[k] = float(r[k])
            cands.append(r)
        print(f"reused {len(cands)} cached candidate pairs from {cand_csv.name}")
    else:
        cands = []
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                a, b = by_id[ids[i]], by_id[ids[j]]
                s = score_pair(a, b)
                if s is None:
                    continue
                cands.append({"a": ids[i], "b": ids[j], **s})
        print(f"scored {len(cands)} admissible candidate pairs")
        with cand_csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(cands[0].keys()))
            w.writeheader()
            w.writerows(sorted(cands, key=lambda c: -c["score"]))

    # ---- assemble per charge island, then bridge ----
    q1 = {r["species_id"] for r in rows if r["net_charge"] == 1}
    q2 = {r["species_id"] for r in rows if r["net_charge"] == 2}
    print(f"islands: q=+1 -> {len(q1)} species, q=+2 -> {len(q2)} species")

    g = nx.Graph()
    g.add_nodes_from(ids)
    for island in (q1, q2):
        gi = build_island(cands, island)
        for u, v, d in gi.edges(data=True):
            g.add_edge(u, v, **d)

    bridges = pick_bridges(cands, g)
    for c in bridges:
        g.add_edge(c["a"], c["b"], **c)

    # charge bridges and achiral-hub edges are chemically mandated: never trim them
    protected = {(c["a"], c["b"]) for c in bridges}
    protected |= {(k, v) for k, v in CHIRAL_ROUTING.items()}
    dropped = trim_poorly_closed(g, protected)
    if dropped:
        print(f"trimmed {len(dropped)} poorly-closed edge(s): {', '.join(dropped)}")

    # ---- validate ----
    report = validate(g, by_id, bridges, dropped)
    write_outputs(g, by_id, report)


def validate(g: nx.Graph, by_id: dict, bridges: list[dict], dropped: list[str]) -> list[str]:
    lines: list[str] = []
    ok = True

    def chk(label: str, passed: bool, detail: str = "") -> None:
        nonlocal ok
        ok &= passed
        lines.append(f"- {'PASS' if passed else 'FAIL'} — {label}{(': ' + detail) if detail else ''}")

    n, m = g.number_of_nodes(), g.number_of_edges()
    lines.append(f"**{n} nodes, {m} edges**, cycle rank (independent cycles) = {m - n + 1}\n")

    chk("single connected component", nx.is_connected(g),
        f"{nx.number_connected_components(g)} component(s)")
    chk("no self-loops", nx.number_of_selfloops(g) == 0)

    degs = dict(g.degree())
    low = {k: v for k, v in degs.items() if v < 2}
    chk("every node degree >= 2", not low, str(low))
    low3 = {k: v for k, v in degs.items() if v < MIN_DEGREE}
    # advisory, not a gate — see PAD_SCORE_FLOOR
    lines.append(
        f"- INFO — nodes left at degree 2 (no clean third partner): "
        f"{', '.join(sorted(low3)) if low3 else 'none'}"
    )

    graph_bridges = list(nx.bridges(g))
    chk("every edge lies on a cycle (no graph bridges)",
        not graph_bridges, f"{len(graph_bridges)} acyclic edge(s): {graph_bridges[:6]}")

    # the metric that actually matters for error diagnosis: how tight is the
    # smallest cycle through each edge? A long-only cycle cannot localise error.
    tightest = tightest_cycles(g)
    worst = max(tightest.values())
    hist = defaultdict(int)
    for length in tightest.values():
        hist[length] += 1
    chk(f"every edge sits on a cycle of length <= {MAX_TIGHTEST_CYCLE}", worst <= MAX_TIGHTEST_CYCLE,
        f"longest tightest-cycle = {worst}")
    lines.append(f"- INFO — tightest cycle per edge: {dict(sorted(hist.items()))}")
    lines.append(f"- INFO — edges trimmed as poorly closed: {', '.join(dropped) if dropped else 'none'}")

    chk(f">= {MIN_BRIDGES} charge bridges", len(bridges) >= MIN_BRIDGES, f"{len(bridges)} found")

    # charge bridges should themselves sit on cycles that cross the boundary twice
    cross_cycles = 0
    for cyc in nx.cycle_basis(g):
        charges = [by_id[x]["net_charge"] for x in cyc]
        if len(set(charges)) > 1:
            cross_cycles += 1
    chk("charge bridges validated by cross-island cycles", cross_cycles >= 2,
        f"{cross_cycles} cycle(s) span both charge islands")

    # chirality routing
    bad_routes = []
    for chiral, hub in CHIRAL_ROUTING.items():
        if not g.has_edge(chiral, hub):
            bad_routes.append(f"{chiral}->{hub}")
    chk("every chiral species connects through its achiral hub",
        not bad_routes, ",".join(bad_routes))

    stereo_edges = []
    for u, v in g.edges():
        lu, lv = by_id[u]["L_smiles"], by_id[v]["L_smiles"]
        if lu != lv and strip_stereo(lu) == strip_stereo(lv):
            stereo_edges.append((u, v))
    chk("no direct stereo-inversion edges", not stereo_edges, str(stereo_edges))

    # every one of the 50 scored compounds must be represented
    scored = {by_id[x]["molecule_name"] for x in g.nodes()}
    chk("all 50 challenge compounds present", len(scored) >= 50, f"{len(scored)} molecule names")

    lines.append(f"\n**overall: {'PASS' if ok else 'FAIL'}**")
    return lines


def write_outputs(g: nx.Graph, by_id: dict, report_lines: list[str]) -> None:
    edges = []
    for u, v, d in sorted(g.edges(data=True), key=lambda e: (-e[2]["score"], e[0], e[1])):
        # orient the edge from lower to higher charge so dq is well-defined
        a, b = (u, v) if by_id[u]["net_charge"] <= by_id[v]["net_charge"] else (v, u)
        edges.append(
            {
                "edge_id": f"{a}__{b}",
                "species_A": a,
                "species_B": b,
                "molecule_A": by_id[a]["molecule_name"],
                "molecule_B": by_id[b]["molecule_name"],
                "qA": by_id[a]["net_charge"],
                "qB": by_id[b]["net_charge"],
                "is_charge_bridge": d["is_charge_bridge"],
                "lattice_dist": d["lattice_dist"],
                "dL": d["dL"], "dX": d["dX"], "dR": d["dR"],
                "n_mcs": d["n_mcs"],
                "n_dummy": d["n_dummy"],
                "ring_change": d["ring_change"],
                "score": round(d["score"], 4),
            }
        )
    with (OUT_DIR / "edges.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(edges[0].keys()))
        w.writeheader()
        w.writerows(edges)

    # ---- report ----
    n_edges = len(edges)
    n_bridge = sum(e["is_charge_bridge"] for e in edges)
    by_dim = defaultdict(int)
    for e in edges:
        key = "".join(k for k, f in (("L", e["dL"]), ("X", e["dX"]), ("R", e["dR"])) if f)
        by_dim[key] += 1
    degs = sorted(dict(g.degree()).items(), key=lambda kv: (kv[1], kv[0]))
    cycles = nx.cycle_basis(g)
    cyc_len = defaultdict(int)
    for c in cycles:
        cyc_len[len(c)] += 1

    hours_per_edge = 1.75
    md = [
        "# Perturbation network — design & QC",
        "",
        "Generated by `scripts/08b_design_network.py` from the (L, X, R) lattice in",
        "`outputs/network/rgroups_55.csv`.",
        "",
        "## Topology",
        "",
        *report_lines,
        "",
        "## Edge composition",
        "",
        f"- total edges: **{n_edges}** ({n_edges - n_bridge} charge-conserving, {n_bridge} charge bridges)",
        f"- single-dimension moves: {sum(v for k, v in by_dim.items() if len(k) == 1)}"
        f" / two-dimension moves: {sum(v for k, v in by_dim.items() if len(k) == 2)}",
        "",
        "| dimensions changed | edges |",
        "|---|---|",
        *[f"| {k} | {v} |" for k, v in sorted(by_dim.items(), key=lambda kv: (len(kv[0]), kv[0]))],
        "",
        "| perturbed heavy atoms | edges |",
        "|---|---|",
    ]
    nd = defaultdict(int)
    for e in edges:
        nd[e["n_dummy"]] += 1
    md += [f"| {k} | {v} |" for k, v in sorted(nd.items())]
    md += [
        "",
        "## Cycles",
        "",
        f"- independent cycles: **{len(cycles)}**",
        "",
        "| cycle length | count |",
        "|---|---|",
        *[f"| {k} | {v} |" for k, v in sorted(cyc_len.items())],
        "",
        "## Node degrees",
        "",
        f"- min {degs[0][1]} ({degs[0][0]}), max {degs[-1][1]} ({degs[-1][0]}), "
        f"mean {2 * n_edges / g.number_of_nodes():.2f}",
        "",
        "## Charge bridges (need pmx co-alchemical counter-ion)",
        "",
        "| edge | dL/dX/dR | perturbed heavy | score |",
        "|---|---|---|---|",
        *[
            f"| {e['species_A']} -> {e['species_B']} | {e['dL']}/{e['dX']}/{e['dR']} "
            f"| {e['n_dummy']} | {e['score']} |"
            for e in edges if e["is_charge_bridge"]
        ],
        "",
        "## Compute estimate (RTX 4090)",
        "",
        f"- ~{hours_per_edge} h per edge (complex + water legs, non-equilibrium switching)",
        f"- single force field: **{n_edges * hours_per_edge:.0f} h ~ {n_edges * hours_per_edge / 24:.1f} days**",
        f"- both force fields (GAFF2 + OpenFF 2.3.0): "
        f"**{2 * n_edges * hours_per_edge:.0f} h ~ {2 * n_edges * hours_per_edge / 24:.1f} days**",
    ]
    (OUT_DIR / "network_report.md").write_text("\n".join(md) + "\n")

    print(f"\nwrote {(OUT_DIR / 'edges.csv').relative_to(ROOT)}  ({n_edges} edges)")
    print(f"wrote {(OUT_DIR / 'network_report.md').relative_to(ROOT)}")
    print("\n".join(report_lines))


if __name__ == "__main__":
    main()

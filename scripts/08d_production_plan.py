#!/usr/bin/env python
"""
08d — Merge the network with the hybrid QC into a per-edge production plan.

08c showed that the hybrids all build, but not that they are all equally easy. The
expensive ones are structural, not accidental: the mandatory achiral-hub edges are
5-ring <-> 4-ring contractions, which pmx cannot map atom-for-atom (correctly — the
ring really is different), so ~half the atoms decouple on both sides. Those edges
need more switching sampling, and the charge bridges need it too because the
co-alchemical ion makes them the most delicate edges in the network.

Rather than run every edge at the cost of the worst one, this assigns a sampling
tier per edge and reports the resulting GPU budget.

Outputs
  outputs/network/production_plan.csv   per-edge sampling tier for the 09 run scripts
"""

from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NET_DIR = ROOT / "outputs" / "network"

# tier -> (n_switches, switch_ps, equilibration_ns, est_hours_per_edge)
# Hours are per edge and cover both the complex and water legs on one RTX 4090,
# scaled from the 1.75 h/edge baseline measured for this 27.6k-atom system.
TIERS = {
    "A_standard": (80, 50, 6, 1.75),
    "B_extended": (100, 100, 6, 3.20),
    "C_heavy": (120, 200, 12, 6.50),
}

# Switch length for the complex leg as a multiple of the tier value.
#
# This was provisionally set to 2, on the hypothesis that the complex leg's
# forward/reverse work asymmetry (2.19x wider forward distribution at tier A) was
# dissipation driven and would narrow with slower switching. The calibration
# (scripts/09c_calibrate_switch_length.py, A_023__A_050 complex leg, same
# equilibration and frames throughout) refutes that:
#
#   switch ps   fwd std  rev std   ratio   hysteresis   Conv           BAR dG
#   50            12.31     5.63    2.19       37.5     0.22 +- 0.20     5.00
#   100           11.04     5.23    2.11       33.4     0.33 +- 0.11     4.85
#   200           10.95     4.65    2.35       30.1     0.26 +- 0.13     4.87
#
# Quadrupling the switch length does not move the ratio (2.19 -> 2.11 -> 2.35, a
# flat line within the ~11% uncertainty of a width ratio from 80 switches) and
# does not improve Conv (all three consistent with ~0.27). Dissipation does fall
# as expected -- hysteresis 37.5 -> 30.1 kJ/mol -- but that is not what the
# asymmetry was made of.
#
# The asymmetry is a property of the end-state ensembles, not of switching speed:
# the same edge is symmetric in water (ratio 1.14) and asymmetric only in the
# protein, because growing a group into a constrained pocket samples a wider work
# distribution than removing one. BAR does not assume equal widths, only overlap.
#
# The positive result is that BAR dG is stable at 5.00 / 4.85 / 4.87 kJ/mol across
# a fourfold range of switch length -- an independence check that says tier-A
# sampling was already adequate for the estimate. So the complex leg gets the tier
# length, and the speedup is not spent here.
COMPLEX_SWITCH_MULT = 1


def classify(edge: dict, qc: dict) -> tuple[str, str]:
    """Return (tier, reason)."""
    dummies = int(qc["n_dummy_A"]) + int(qc["n_dummy_B"])
    score = float(qc["pmx_score"]) if qc["pmx_score"] else 0.0

    if int(edge["is_charge_bridge"]):
        return "C_heavy", "charge bridge (co-alchemical ion + finite-size correction)"
    if dummies > 28 or score >= 0.38:
        return "C_heavy", f"large decoupled region ({dummies} dummies, map score {score:.2f})"
    if dummies > 20 or score >= 0.30:
        return "B_extended", f"moderate perturbation ({dummies} dummies, map score {score:.2f})"
    return "A_standard", f"clean morph ({dummies} dummies, map score {score:.2f})"


def main() -> None:
    edges = list(csv.DictReader((NET_DIR / "edges.csv").open()))
    qc_rows = list(csv.DictReader((NET_DIR / "hybrid_qc.csv").open()))
    qc = {(r["edge_id"], r["ff"]): r for r in qc_rows}

    missing = [e["edge_id"] for e in edges if (e["edge_id"], "gaff2") not in qc]
    if missing:
        raise SystemExit(f"hybrid QC missing for {len(missing)} edge(s): {missing[:5]} — run 08c")
    not_ok = [r["edge_id"] for r in qc_rows if r["status"] != "OK"]
    if not_ok:
        raise SystemExit(f"refusing to plan: {len(not_ok)} hybrid(s) failed QC: {sorted(set(not_ok))}")

    out = []
    for e in edges:
        # the two force fields produced identical mappings (verified in 08c), so
        # gaff2 is representative for tiering
        tier, reason = classify(e, qc[(e["edge_id"], "gaff2")])
        n_sw, sw_ps, eq_ns, hours = TIERS[tier]
        out.append(
            {
                "edge_id": e["edge_id"],
                "species_A": e["species_A"], "species_B": e["species_B"],
                "molecule_A": e["molecule_A"], "molecule_B": e["molecule_B"],
                "qA": e["qA"], "qB": e["qB"],
                "is_charge_bridge": e["is_charge_bridge"],
                "lattice_move": "".join(
                    k for k, f in (("L", e["dL"]), ("X", e["dX"]), ("R", e["dR"])) if int(f)
                ),
                "n_dummy_heavy": e["n_dummy"],
                "n_dummy_total": int(qc[(e["edge_id"], "gaff2")]["n_dummy_A"])
                + int(qc[(e["edge_id"], "gaff2")]["n_dummy_B"]),
                "map_score": qc[(e["edge_id"], "gaff2")]["pmx_score"],
                "lomap_score": e["score"],
                "tier": tier,
                "n_switches": n_sw,
                "switch_ps": sw_ps,
                "switch_ps_complex": sw_ps * COMPLEX_SWITCH_MULT,
                "switch_ps_water": sw_ps,
                "equil_ns": eq_ns,
                "est_hours_per_ff": hours,
                "reason": reason,
            }
        )

    out.sort(key=lambda r: (r["tier"], -float(r["lomap_score"])))
    with (NET_DIR / "production_plan.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    counts = Counter(r["tier"] for r in out)
    hours = defaultdict(float)
    for r in out:
        hours[r["tier"]] += r["est_hours_per_ff"]
    total = sum(hours.values())

    print(f"wrote {(NET_DIR / 'production_plan.csv').relative_to(ROOT)}  ({len(out)} edges)\n")
    print(f"{'tier':<12} {'edges':>5} {'switches':>9} {'cplx ps':>8} {'wat ps':>7} {'h/FF':>7}")
    for tier in TIERS:
        n_sw, sw_ps, _, _ = TIERS[tier]
        print(f"{tier:<12} {counts[tier]:>5} {n_sw:>9} "
              f"{sw_ps * COMPLEX_SWITCH_MULT:>8} {sw_ps:>7} {hours[tier]:>7.0f}")
    print(f"{'TOTAL':<12} {len(out):>5} {'':>9} {'':>8} {'':>7} {total:>7.0f}")
    print(f"\ncomplex-leg switches are {COMPLEX_SWITCH_MULT}x the tier length "
          f"(work-asymmetry correction); the h/FF column above is the pre-MPS, "
          f"pre-correction estimate and is superseded by the measured budget.")
    print(f"\nsingle force field : {total:.0f} h  = {total / 24:.1f} days")
    print(f"both force fields  : {2 * total:.0f} h  = {2 * total / 24:.1f} days")
    print("\nflat tier-A everywhere would be "
          f"{len(out) * TIERS['A_standard'][3]:.0f} h/FF but would under-sample "
          f"{counts['B_extended'] + counts['C_heavy']} edges.")
    print("\ntier C edges (run and inspect these first):")
    for r in out:
        if r["tier"] == "C_heavy":
            print(f"  {r['edge_id']:<24} {r['lattice_move']:<3} {r['reason']}")


if __name__ == "__main__":
    main()

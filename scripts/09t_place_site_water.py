#!/usr/bin/env python
"""
09t — Put one water into a named conserved site, by moving a bulk water there.

WHY THIS EXISTS. `notes/01_system_and_setup.md` measured that the C1 site -- 0% SASA, ~7 A below the
S1 floor -- is occupied in one end state and empty in the other in 3 of 6 edges,
even though both end states grompp from the same `em.gro`. The cause is not the
alchemical change: it is that `gmx solvate` places a binding-site crystal water
correctly only 29 +- 16% of the time (Behera et al. 2025, doi:10.1021/acs.jcim.5c00947,
measured on this exact tool), and that plain MD cannot fix it afterwards -- Ge et
al. 2022 (doi:10.1021/acs.jctc.1c00590) rehydrate only 6 of 10 buried sites with
70-700 ns blocks. Our own trace agrees: one entry at 0.2 ns across four 6 ns
trajectories, zero exits. Whatever the first nanosecond happens to do is frozen
in for the rest of the run.

WHY IT MOVES A WATER RATHER THAN INSERTING ONE. Inserting changes the SOL count
and so needs `topol.top` edited in step; moving the nearest bulk water leaves the
count alone and the topology untouched. The water it takes comes from a bulk of
~12,000, where one molecule's position is immaterial, and energy minimisation
relaxes it into the site afterwards.

WHY IT RUNS BEFORE genion AND NOT LATER. At that moment the only waters present
are solvate's, so "the nearest bulk water" is unambiguous, and the structure is
still the one both end states are built from -- which is what makes the
placement identical in state A and state B by construction. That matters: Ben-
Shalom et al. 2020 (doi:10.1021/acs.jctc.0c00785) raised hysteresis 7-fold by
placing *different* waters for the two ligands of an edge, with no accuracy gain.
One water set, placed identically in both end states, is the condition this
script exists to satisfy.

WHAT IT DOES NOT DO. It does not decide whether the water belongs there. It
reports what it did and what the geometry came out as, and a run made with it is
not comparable with a run made without it -- that comparison is the measurement,
and adopting the result is not this script's call.

    scripts/09t_place_site_water.py --gro solvated.gro --site C1
    scripts/09t_place_site_water.py --gro solvated.gro --site C1 --dry-run
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]

# The H-bond partners that define each site, as (chain, resid, atom). Chain 0 is
# NS2B, chain 1 is NS3; they share a numbering range, so they are told apart by
# order, not by residue id. Taken from 09s, which measured the occupancies.
SITES: dict[str, dict] = {
    "C1": {
        # The three the literature names for this site. Ser163 OG donates, Leu149
        # O and Ala164 O accept.
        "hbond": [(1, 163, "OG"), (1, 149, "O"), (1, 164, "O")],
        # Two more that 09s uses to locate the site; they seed the search box but
        # are not required to be at H-bond distance.
        "seed": [(1, 152, "N"), (1, 151, "N")],
        "note": "buried, 0% SASA, ~7 A below the S1 floor, conserved in 8 DENV "
                "entries across 3 serotypes and every ZIKV complex",
    },
}

HB_MIN, HB_MAX = 2.6, 3.2       # A -- an H-bond to the water oxygen
CLEAR_MIN = 2.6                 # A -- closest approach to any other heavy atom
OCCUPIED_A = 1.2                # A -- a water already this close means done
GRID_HALF, GRID_STEP = 3.0, 0.1  # A -- search box half-width and spacing

WATER_RES = {"SOL", "HOH", "WAT"}
# Hydrogens in a .gro are named H*, plus the gro-specific HW1/HW2 and MW/EPW.
def _is_heavy(atom: str) -> bool:
    return not (atom.startswith("H") or atom in {"MW", "EPW"})


def parse_gro(path: Path):
    """Rows of (resid, resname, atom, index) plus coordinates in A and the box."""
    lines = path.read_text().splitlines()
    n = int(lines[1])
    body = lines[2:2 + n]
    rows, xyz = [], np.empty((n, 3))
    for i, l in enumerate(body):
        rows.append((int(l[0:5]), l[5:10].strip(), l[10:15].strip(), i))
        xyz[i] = (float(l[20:28]), float(l[28:36]), float(l[36:44]))
    box = np.array([float(x) for x in lines[2 + n].split()[:3]]) * 10.0
    return lines, n, rows, xyz * 10.0, box


def tag_chains(rows):
    """Chain index per atom, delimited by the NME caps -- same rule as 09s."""
    order, prev = [], None
    for r in rows:
        if prev is None or r[0] != prev:
            order.append(r[1])
        prev = r[0]
    cur, res_chain = 0, []
    for rn in order:
        res_chain.append(cur)
        if rn == "NME":
            cur += 1
    out, ridx, prev = [], -1, None
    for r in rows:
        if prev is None or r[0] != prev:
            ridx += 1
        prev = r[0]
        out.append(res_chain[ridx])
    return out


def mic(v, box):
    return v - box * np.round(v / box)


def find(rows, chains, spec):
    """Index of one (chain, resid, atom); raises if it is not unique."""
    chain, resid, atom = spec
    hit = [r[3] for r, c in zip(rows, chains)
           if c == chain and r[0] == resid and r[2] == atom]
    if len(hit) != 1:
        raise SystemExit(f"09t: {spec} matched {len(hit)} atoms, expected 1 — "
                         f"the structure is not the one this site was defined on")
    return hit[0]


def best_position(xyz, box, hb_idx, heavy_idx, seed_idx):
    """The point with the most room that still H-bonds to every named partner.

    Grid search rather than trilateration on purpose: three spheres intersect in
    at most two points, and both can sit inside an atom. Searching for clearance
    subject to the H-bond window answers "is there room for a water here at all",
    which is the question, and says so when there is not.
    """
    anchors = xyz[hb_idx]
    centre = xyz[list(hb_idx) + list(seed_idx)].mean(axis=0)
    g = np.arange(-GRID_HALF, GRID_HALF + 1e-9, GRID_STEP)
    gx, gy, gz = np.meshgrid(g, g, g, indexing="ij")
    pts = centre + np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)

    # H-bond window against every named partner
    keep = np.ones(len(pts), dtype=bool)
    for a in anchors:
        d = np.linalg.norm(mic(pts - a, box), axis=1)
        keep &= (d >= HB_MIN) & (d <= HB_MAX)
    pts = pts[keep]
    if not len(pts):
        return None, None, None

    # clearance against every heavy atom that is not one of the partners
    others = np.array([i for i in heavy_idx if i not in set(hb_idx)])
    # only atoms that could possibly matter, to keep this cheap
    near = others[np.linalg.norm(mic(xyz[others] - centre, box), axis=1) < 10.0]
    clear = np.full(len(pts), np.inf)
    for i in near:
        d = np.linalg.norm(mic(pts - xyz[i], box), axis=1)
        clear = np.minimum(clear, d)
    j = int(clear.argmax())
    return pts[j], float(clear[j]), [float(np.linalg.norm(mic(pts[j] - a, box)))
                                     for a in anchors]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gro", required=True, type=Path,
                    help="solvated structure, written in place")
    ap.add_argument("--site", default="C1", choices=sorted(SITES))
    ap.add_argument("--dry-run", action="store_true",
                    help="report and change nothing")
    opts = ap.parse_args()

    site = SITES[opts.site]
    lines, n, rows, xyz, box = parse_gro(opts.gro)
    chains = tag_chains(rows)

    hb_idx = [find(rows, chains, s) for s in site["hbond"]]
    seed_idx = [find(rows, chains, s) for s in site["seed"]]
    heavy_idx = [r[3] for r in rows
                 if r[1] not in WATER_RES and _is_heavy(r[2])]
    wat_o = [r[3] for r in rows if r[1] in WATER_RES and r[2] in ("OW", "O")]

    print(f"09t site {opts.site}: {site['note']}")
    print(f"  partners: " + ", ".join(
        f"{s[1]}{'' if s[0] else '(NS2B)'}:{s[2]}" for s in site["hbond"]))

    # Is it already occupied? solvate gets this right about 29% of the time, so
    # reporting which case we are in is half the point of running this.
    d_now, j_now = (None, None)
    if wat_o:
        W = xyz[wat_o]
        centre = xyz[hb_idx + seed_idx].mean(axis=0)
        d = np.linalg.norm(mic(W - centre, box), axis=1)
        k = int(d.argmin())
        d_now, j_now = float(d[k]), wat_o[k]
    print(f"  nearest water before: {d_now:.2f} A" if d_now is not None
          else "  no water in this structure")

    target, clear, hb = best_position(xyz, box, hb_idx, heavy_idx, seed_idx)
    if target is None:
        print(f"  NO POSITION satisfies {HB_MIN}-{HB_MAX} A to all partners — "
              f"not placing anything. The site is not open in this structure.")
        return 3
    print(f"  best position: clearance {clear:.2f} A, "
          f"H-bonds " + ", ".join(f"{x:.2f}" for x in hb))
    if clear < CLEAR_MIN:
        print(f"  clearance below {CLEAR_MIN} A — refusing to place a water into "
              f"an atom. Nothing changed.")
        return 3

    if d_now is not None and d_now <= OCCUPIED_A:
        print(f"  already occupied ({d_now:.2f} A <= {OCCUPIED_A}) — "
              f"nothing to do, and that is a result, not a failure")
        return 0

    # Move the nearest bulk water, rigidly, so its oxygen lands on the target.
    mates = [i for i in range(j_now, min(j_now + 4, n))
             if rows[i][0] == rows[j_now][0] and rows[i][1] in WATER_RES]
    shift = target - xyz[j_now]
    print(f"  moving SOL resid {rows[j_now][0]} ({len(mates)} atoms) "
          f"{np.linalg.norm(shift):.2f} A into the site")

    if opts.dry_run:
        print("  --dry-run: nothing written")
        return 0

    out = list(lines)
    for i in mates:
        new = (xyz[i] + shift) / 10.0           # back to nm
        l = out[2 + i]
        out[2 + i] = (l[:20] + f"{new[0]:8.3f}{new[1]:8.3f}{new[2]:8.3f}"
                      + l[44:])
    opts.gro.write_text("\n".join(out) + "\n")
    print(f"  wrote {opts.gro} — SOL count unchanged, topology untouched")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

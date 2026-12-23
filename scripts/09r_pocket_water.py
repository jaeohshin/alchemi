#!/usr/bin/env python
"""
09r — Did bulk solvent find the buried sites, now that the crystal waters are gone?

The reference complex arrived with every HOH stripped, so restoring
crystallographic waters would mean importing them from an external PDB entry and
choosing which to keep. Before making that choice it is worth asking a cheaper
question of the runs we already have: at the end of 6 ns of equilibration, is
there water sitting in buried positions next to the ligand?

If there is, bulk solvent reached those sites on its own and stripping them cost
little. If there is none, two very different things could be true -- the site
has no buried positions to fill (it is an open, solvent-exposed groove), or it
has them and water cannot reach them on this timescale. This script cannot tell
those apart; the structural literature on the target has to. What it can do is
say which of the two questions we are in.

Burial is measured as the number of protein heavy atoms within 6 A of a water
oxygen, and the threshold is calibrated from the run's own bulk water rather
than assumed: bulk is read off the distribution of every water in the box.

Reads only the final equilibration frames (eq0.gro / eq1.gro), which survive
after the trajectories are deleted. No GPU, no trajectory, no network.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import mdtraj as md
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "outputs" / "pmx_runs"

NEAR_LIG_NM = 0.6        # a water this close to the ligand is in its first shell
BURIAL_NM = 0.6          # radius over which protein heavy atoms are counted
ION_RES = {"NA", "CL"}


def burial_counts(frame: md.Trajectory) -> dict:
    """Per-water protein-heavy-atom neighbour counts, plus the ligand's own shell."""
    top = frame.topology
    xyz = frame.xyz[0]

    water_o = np.array([a.index for a in top.atoms
                        if a.residue.name in ("SOL", "HOH") and a.element.symbol == "O"])
    lig = np.array([a.index for a in top.atoms if a.residue.name == "LIG"])
    prot_heavy = np.array([a.index for a in top.atoms
                           if a.residue.name not in {"SOL", "HOH", "LIG"} | ION_RES
                           and a.element.symbol != "H"])
    if water_o.size == 0 or lig.size == 0 or prot_heavy.size == 0:
        return {}

    # Distances are computed with the box, so a water across a periodic face is
    # not counted as distant. mdtraj's compute_distances needs pairs, which is
    # 10^8 pairs here -- too many -- so neighbour lists are used instead.
    near_lig = md.compute_neighbors(frame, NEAR_LIG_NM, lig, haystack_indices=water_o)[0]

    counts = {}
    for w in near_lig:
        nb = md.compute_neighbors(frame, BURIAL_NM, np.array([w]),
                                  haystack_indices=prot_heavy)[0]
        counts[int(w)] = int(nb.size)

    # Calibrate what "enclosed" means from this box rather than from a number
    # somewhere else -- but calibrate against the water that TOUCHES the
    # protein, not against all of it. Most of the box is far from the protein,
    # so a quantile over every water is set by the tail of surface water and
    # bounced between 12 and 29 neighbours across frames. The comparison that
    # means something is: more enclosed than almost any water on the surface.
    rng = np.random.default_rng(0)
    sample = rng.choice(water_o, size=min(3000, water_o.size), replace=False)
    bulk = []
    for w in sample:
        nb = md.compute_neighbors(frame, BURIAL_NM, np.array([w]),
                                  haystack_indices=prot_heavy)[0]
        bulk.append(int(nb.size))
    all_arr = np.array(bulk)
    surface = all_arr[all_arr > 0]
    bulk_arr = surface if surface.size >= 50 else all_arr

    vals = np.array(sorted(counts.values())) if counts else np.array([])
    # A water is called buried when it has more protein neighbours than 99% of
    # the box's waters do. That is a statement about this structure, not a
    # literature cutoff.
    thresh = float(np.quantile(bulk_arr, 0.99))
    return {
        "n_water_near_lig": int(len(counts)),
        "n_surface_water_sampled": int(bulk_arr.size),
        "surface_median_neighbours": float(np.median(bulk_arr)),
        "surface_p99_neighbours": thresh,
        "near_lig_max_neighbours": int(vals.max()) if vals.size else 0,
        "near_lig_median_neighbours": float(np.median(vals)) if vals.size else 0.0,
        "n_buried": int((vals > thresh).sum()) if vals.size else 0,
        "buried_neighbour_counts": [int(v) for v in vals if v > thresh],
    }


def empty_cavities(frame: md.Trajectory, grid_nm: float = 0.05) -> dict:
    """Find enclosed empty volume next to the ligand -- a void water never filled.

    burial_counts() can only see water that IS there. A site that stayed empty
    leaves no trace in it, and that is the case the crystal-water question is
    actually about. So: grid the neighbourhood of the ligand, keep the points
    that are far enough from every heavy atom (protein, ligand, AND water
    oxygen) to host a water oxygen, drop the ones that are out in the solvent,
    and see whether what remains is big enough to be a water site.

    A cluster is reported in units of water molecules: the volume of one water
    in bulk TIP3P is about 30 A^3.
    """
    from scipy.spatial import cKDTree
    from scipy import ndimage

    top = frame.topology
    xyz = frame.xyz[0]
    lig = np.array([a.index for a in top.atoms if a.residue.name == "LIG"])
    if lig.size == 0:
        return {}
    heavy = np.array([a.index for a in top.atoms if a.element.symbol != "H"])
    prot_heavy = np.array([a.index for a in top.atoms
                           if a.residue.name not in {"SOL", "HOH", "LIG"} | ION_RES
                           and a.element.symbol != "H"])

    lo = xyz[lig].min(axis=0) - 0.8
    hi = xyz[lig].max(axis=0) + 0.8
    axes = [np.arange(lo[d], hi[d], grid_nm) for d in range(3)]
    shape = tuple(len(a) for a in axes)
    pts = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)

    # Far enough from every heavy atom that a water oxygen would fit. 0.26 nm
    # is a little under a water-oxygen-to-heavy-atom contact distance, so this
    # is permissive: it over-reports empty space rather than hiding it.
    free = cKDTree(xyz[heavy]).query(pts, k=1)[0] > 0.26
    # Enclosed by protein rather than open to solvent.
    n_prot = np.array([len(x) for x in
                       cKDTree(xyz[prot_heavy]).query_ball_point(pts, 0.6)])
    enclosed = n_prot >= 20

    mask = (free & enclosed).reshape(shape)
    labels, n = ndimage.label(mask)
    vox_A3 = (grid_nm * 10) ** 3
    sizes = ndimage.sum(mask, labels, range(1, n + 1)) * vox_A3 if n else np.array([])
    waters = sizes / 30.0
    big = sorted((float(round(w, 2)) for w in waters if w >= 1.0), reverse=True)
    return {
        "cavity_clusters_ge_1_water": len(big),
        "cavity_sizes_in_waters": big[:10],
        "largest_cavity_waters": big[0] if big else 0.0,
        "total_enclosed_empty_waters": float(round(waters[waters >= 1.0].sum(), 2))
                                        if len(big) else 0.0,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--glob", default="*/*/*/complex/eq[01].gro",
                    help="which frames to read, relative to outputs/pmx_runs")
    ap.add_argument("--json", type=Path, default=None)
    opts = ap.parse_args()

    frames = sorted(RUNS.glob(opts.glob))
    if not frames:
        raise SystemExit(f"no frames matched {opts.glob} under {RUNS}")

    out = []
    print(f"{'run':44s} {'state':5s} {'near':>5s} {'surf_med':>8s} "
          f"{'p99':>5s} {'max':>5s} {'buried':>6s} {'voids':>7s} {'biggest':>7s}")
    for f in frames:
        rel = f.relative_to(RUNS)
        state = f.stem[-1]
        try:
            res = burial_counts(md.load(str(f)))
        except Exception as exc:                              # pragma: no cover
            print(f"{str(rel.parent.parent):44s} {state:5s} unreadable: {exc}")
            continue
        if not res:
            print(f"{str(rel.parent.parent):44s} {state:5s} "
                  f"no ligand or no water in this frame")
            continue
        try:
            res.update(empty_cavities(md.load(str(f))))
        except Exception as exc:                              # pragma: no cover
            res["cavity_error"] = str(exc)
        res["run"] = str(rel.parent.parent)
        res["state"] = int(state)
        out.append(res)
        print(f"{res['run']:44s} {state:5s} {res['n_water_near_lig']:5d} "
              f"{res['surface_median_neighbours']:8.1f} {res['surface_p99_neighbours']:5.0f} "
              f"{res['near_lig_max_neighbours']:5d} {res['n_buried']:6d} "
              f"{res.get('cavity_clusters_ge_1_water', -1):7d} "
              f"{res.get('largest_cavity_waters', 0.0):7.1f}")

    if out:
        tot = sum(r["n_buried"] for r in out)
        print(f"\n{len(out)} frames; {tot} waters sit in positions more enclosed "
              f"than 99% of the box's own water.")
        if tot == 0:
            print("  Zero buried waters. That is consistent with an open, "
                  "solvent-exposed site (nothing to fill) AND with an enclosed "
                  "site water cannot reach in 6 ns. The void column below is "
                  "what tells those apart.")
        else:
            print("  Bulk solvent reached enclosed positions next to the ligand "
                  "on its own.")
        voids = [r for r in out if r.get("cavity_clusters_ge_1_water", 0) > 0]
        print(f"  Enclosed empty volume big enough for a water: "
              f"{len(voids)} of {len(out)} frames.")
        if not voids:
            print("  No frame has a dry enclosed site. Nothing is waiting to be "
                  "filled by a crystal water that is not already filled by bulk.")
        else:
            paired = {}
            for r in out:
                paired.setdefault(r["run"], {})[r["state"]] = \
                    r.get("cavity_clusters_ge_1_water", 0)
            both = [k for k, v in paired.items() if min(v.values()) > 0]
            print(f"  Of those, {len(both)} appear in BOTH end states of the "
                  f"same run. A void in one end state only is a single-snapshot "
                  f"fluctuation; one in both is a candidate dry site.")
        print("  Limits: one frame per end state, so a site that opens and "
              "closes is under-sampled; geometry only, so a filled site is not "
              "thereby a correctly ordered one; and the 0.26 nm clearance "
              "over-reports empty space, which makes a zero here the "
              "conservative direction.")
    if opts.json:
        opts.json.write_text(json.dumps(out, indent=2))
        print(f"wrote {opts.json}")


if __name__ == "__main__":
    sys.exit(main())

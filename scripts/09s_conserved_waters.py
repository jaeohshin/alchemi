#!/usr/bin/env python
"""
09s — Are the conserved crystallographic water sites occupied in our runs?

09r asks a generic question: is anything near the ligand buried, and is any
enclosed space empty. This asks a specific one. A survey of every DENV protease
entry in the PDB (2026-12-23, notes/01_system_and_setup.md) found that the substrate groove resolves
waters reliably and that four positions recur across independent entries. Only
one of them is actually buried; the rest are 13-39% solvent-exposed and are
displaced by a substrate-like ligand. Those are named sites with named H-bond
partners, so we can go and look at them in our own structures.

The sites, by the residues that hold them (NS3 unless marked NS2B):

  C1   Ser163 OG / Leu149 O / Ala164 O / Asn152 N / Gly151 N
       0% SASA in every crystal frame, conserved in 8 DENV entries across 3
       serotypes and in every ZIKV complex checked. ~7 A below the S1 floor,
       so it is an interior water of the fold rather than a pocket water.
  C12  Asp75 OD1 / Val72 O / NS2B Asp81 O
       the S2 bridge: observed mediating a ligand->protein contact in the
       DENV-3 peptide complex and in two ZIKV complexes of this chemotype.
       Only present if the model is in the CLOSED conformation.
  C8   Tyr150 OH / Phe130 O          the S1 water, displaced by the P1 group
  C4   His51 NE2 / Ser135 OG / Pro132 O   the catalytic/deacylating water

With --trr the whole equilibration is read, not only the final frame, which is
the difference between "this snapshot is empty" and "no water ever got in".

The periodic box is respected throughout. Without it the partner atoms of a
site can be reported 20 A apart and the site looks empty when it is occupied --
measured, on A_018__A_035, before the minimum-image convention went in.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "outputs" / "pmx_runs"

# (chain, residue, atom); chain 0 = NS2B, chain 1 = NS3, in file order
SITES: dict[str, tuple[list[tuple[int, int, str]], str]] = {
    "C1":  ([(1, 163, "OG"), (1, 149, "O"), (1, 164, "O"),
             (1, 152, "N"), (1, 151, "N")], "buried, 0% SASA, below the S1 floor"),
    "C12": ([(1, 75, "OD1"), (1, 72, "O"), (0, 81, "O")], "S2 bridge (closed form only)"),
    "C8":  ([(1, 150, "OH"), (1, 130, "O")], "S1 pocket, displaced by the ligand"),
    "C4":  ([(1, 51, "NE2"), (1, 135, "OG"), (1, 132, "O")], "catalytic"),
}
PRESENT_A = 1.6          # a water this close to the site centre occupies it
ABSENT_A = 3.0           # ...and this far from it means no water is there at all

# Between the two is a judgement the data does not support. A site at 1.73 A and
# the same site at 1.22 A are both occupied and differ only by which side of a
# cutoff they fall; reporting that as a presence/absence difference between two
# end states would have turned one real finding into three.


def parse_gro(path: Path):
    lines = path.read_text().splitlines()
    n = int(lines[1])
    rows = [(int(l[0:5]), l[5:10].strip(), l[10:15].strip()) for l in lines[2:2 + n]]
    box = np.array([float(x) for x in lines[2 + n].split()[:3]]) * 10.0
    return rows, box


def tag_chains(rows):
    """Chain index per atom. The two chains share a numbering range -- NS2B is
    50-87 and NS3 is 17-172 -- so the residue id alone is ambiguous and the
    blocks have to be told apart by order, delimited by their NME caps."""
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
    for i, r in enumerate(rows):
        if prev is None or r[0] != prev:
            ridx += 1
        prev = r[0]
        out.append((res_chain[ridx], r[0], r[1], r[2], i))
    return out


def mic(v, box):
    return v - box * np.round(v / box)


def site_centre(coords_A, pid, box):
    """Average the partners after unwrapping them onto the first, and report how
    tight the cluster is -- a site whose partners are not a cluster is not a
    site, and saying so is cheaper than trusting it."""
    P = coords_A[pid]
    ref = P[0]
    unw = np.vstack([ref, ref + mic(P[1:] - ref, box)])
    c = unw.mean(axis=0)
    return c, float(max(np.linalg.norm(p - c) for p in unw))


def nearest_water(coords_A, wid, centre, box):
    W = coords_A[wid]
    d = np.linalg.norm(mic(W - centre, box), axis=1)
    j = int(d.argmin())
    return float(d[j]), int(wid[j])


def indices(legdir: Path):
    rows, box = parse_gro(legdir / "eq0.gro")
    tagged = tag_chains(rows)
    pid = {}
    for site, (partners, _d) in SITES.items():
        got = []
        for ch, resi, atom in partners:
            m = [r[4] for r in tagged if r[0] == ch and r[1] == resi and r[3] == atom]
            if m:
                got.append(m[0])
        if len(got) >= 2:
            pid[site] = got
    wid = np.array([r[4] for r in tagged if r[2] == "SOL" and r[3].startswith("OW")])
    return pid, wid, box


def final_frames(legdir: Path, state: int, pid, wid):
    rows, box = parse_gro(legdir / f"eq{state}.gro")
    lines = (legdir / f"eq{state}.gro").read_text().splitlines()
    n = int(lines[1])
    xyz = np.array([[float(l[20:28]), float(l[28:36]), float(l[36:44])]
                    for l in lines[2:2 + n]]) * 10.0
    out = {}
    for site, ids in pid.items():
        c, spread = site_centre(xyz, ids, box)
        d, _w = nearest_water(xyz, wid, c, box)
        out[site] = {"d": round(d, 2), "spread": round(spread, 1),
                     "occupied": bool(d < PRESENT_A)}
    return out


def whole_run(legdir: Path, state: int, pid, wid):
    import mdtraj as md
    trr = legdir / f"eq{state}.trr"
    if not trr.exists():
        return None
    t = md.load(str(trr), top=str(legdir / f"eq{state}.gro"))
    out = {}
    for site, ids in pid.items():
        occ, who = [], []
        for fr in range(t.n_frames):
            box = np.diag(t.unitcell_vectors[fr]) * 10.0
            xyz = t.xyz[fr] * 10.0
            c, _s = site_centre(xyz, ids, box)
            d, w = nearest_water(xyz, wid, c, box)
            occ.append(d)
            who.append(w)
        occ = np.array(occ)
        present = occ < PRESENT_A
        ids_seen = {w for w, p in zip(who, present) if p}
        out[site] = {
            "n_frames": int(t.n_frames),
            "frames_occupied": int(present.sum()),
            "fraction": round(float(present.mean()), 3),
            "d_min": round(float(occ.min()), 2),
            "d_median": round(float(np.median(occ)), 2),
            "n_distinct_waters": len(ids_seen),
            "first_occupied_frame": int(np.argmax(present)) if present.any() else None,
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--leg", default="complex")
    ap.add_argument("--trr", action="store_true",
                    help="read the whole equilibration, not only the final frame. "
                         "Slower, and the only way to tell an empty snapshot "
                         "from a site no water ever entered.")
    ap.add_argument("--json", type=Path, default=None)
    opts = ap.parse_args()

    legs = sorted(RUNS.glob(f"*/*/*/{opts.leg}"))
    legs = [d for d in legs if (d / "eq0.gro").exists()]
    if not legs:
        raise SystemExit(f"no {opts.leg} legs with an eq0.gro under {RUNS}")

    results = []
    for legdir in legs:
        run = "/".join(legdir.parts[-4:-1])
        try:
            pid, wid, _box = indices(legdir)
        except Exception as exc:
            print(f"{run:30s} unreadable: {exc}")
            continue
        missing = [s for s in SITES if s not in pid]
        for state in (0, 1):
            if not (legdir / f"eq{state}.gro").exists():
                continue
            rec = {"run": run, "state": state, "sites_not_found": missing}
            rec["final"] = final_frames(legdir, state, pid, wid)
            if opts.trr:
                w = whole_run(legdir, state, pid, wid)
                if w:
                    rec["whole_run"] = w
            results.append(rec)
            cells = " ".join(
                f"{s}:{rec['final'][s]['d']:5.2f}{'*' if rec['final'][s]['occupied'] else ' '}"
                for s in SITES if s in rec["final"])
            extra = ""
            if rec.get("whole_run"):
                extra = "  | " + " ".join(
                    f"{s} {rec['whole_run'][s]['frames_occupied']}/"
                    f"{rec['whole_run'][s]['n_frames']}" for s in SITES
                    if s in rec["whole_run"])
            print(f"{run:30s} eq{state}  {cells}{extra}")

    print("\n* = a water within "
          f"{PRESENT_A} A of the site centre. Final frames, all runs:")
    for site, (_p, desc) in SITES.items():
        vals = [r["final"][site]["d"] for r in results if site in r["final"]]
        if not vals:
            continue
        occ = sum(1 for v in vals if v < PRESENT_A)
        print(f"  {site:4s} {desc:38s} {occ:2d}/{len(vals)} occupied "
              f"(min {min(vals):.2f}, max {max(vals):.2f})")

    # The thing worth shouting about: the two end states of one edge are built
    # from the same em.gro, so a site occupied in one and not the other is a
    # difference the alchemical change did not ask for.
    byrun: dict[str, dict[int, dict]] = {}
    for r in results:
        byrun.setdefault(r["run"], {})[r["state"]] = r["final"]
    for site in SITES:
        split = []
        borderline = []
        for run, st in byrun.items():
            if len(st) != 2 or site not in st.get(0, {}) or site not in st.get(1, {}):
                continue
            lo, hi = sorted((st[0][site]["d"], st[1][site]["d"]))
            if lo < PRESENT_A <= hi:
                (split if hi > ABSENT_A else borderline).append(run)
        if borderline:
            print(f"\n  {site}: {len(borderline)} edge(s) straddle the "
                  f"{PRESENT_A} A cutoff without either state being empty "
                  f"(>{ABSENT_A} A) — not counted as a difference: "
                  f"{', '.join(borderline)}")
        if split:
            print(f"\n  !! {site} is occupied in one end state and not the other in "
                  f"{len(split)} of {sum(1 for s in byrun.values() if len(s) == 2)} "
                  f"edges:")
            for run in split:
                print(f"       {run}")
            print("     Both end states start from the same em.gro, so this is a "
                  "difference\n     the alchemical change did not ask for.")

    if opts.json:
        opts.json.write_text(json.dumps(results, indent=2))
        print(f"\nwrote {opts.json}")


if __name__ == "__main__":
    main()

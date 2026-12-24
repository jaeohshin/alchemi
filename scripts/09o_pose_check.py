#!/usr/bin/env python
"""
09o — Did the ligand keep its pose, and do both end states agree on it?

Mey et al.'s checklist asks, in as many words, to "check your ligands have the
same, biologically correct binding pose", and recommends RMSD plots. Nothing in
this project checked either, on 55 ligands with two-dimension moves and chiral
pairs among them. This closes that gap, at no GPU cost, from the equilibration
trajectories the edge already produced.

Two questions, in order of how badly a wrong answer hurts:

  1. Is the ligand still in the site?  An absolute check: minimum ligand-heavy
     to protein-heavy distance, and RMSD against the placed (minimised) pose.
  2. Do the two end states agree on the pose?  A relative free energy between
     two ligands sitting in different binding modes is not a binding free energy
     difference, however converged each leg looks. Nothing else in this repo
     would notice: the work distributions, the BAR error and the discard scan
     are all computed per leg and would each look perfectly healthy.

Question 2 needs a null, and the trajectory supplies it. The ligand jitters
inside its own basin by some amount; that jitter is the scale against which any
difference between the two end states has to be read. So this does not test the
between-state RMSD against a number chosen in advance. It tests it against the
WITHIN-state RMSD of the same edge, measured from the same frames:

    within   = RMSD(state A frame i, state A reference)
    between  = RMSD(state B frame i, state A reference)

If both end states occupy the same basin, those two distributions coincide. A
fixed threshold would have been wrong here: the first draft of this script
flagged at 0.10 nm, and the healthy bridge edge measures 0.154 nm between states
against 0.144 nm within state B — the invented threshold failed data that passes
its own null comfortably. (notes/03_protocol_and_principles.md, Principle 7.)

Dummy atoms are excluded, and that matters: in a pmx hybrid topology the atoms
that exist only in state B are present in state A as non-interacting ghosts, so
their coordinates there are meaningless. Between-state comparisons use only the
atoms real in both states (28 of 62 for the bridge edge); each within-state
comparison uses the atoms real in that state.

PBC is left to GROMACS -- `trjconv -pbc cluster` over protein+ligand -- because
hand-rolled minimum-image code got this wrong twice: a rhombic dodecahedron box
is not diagonal, and even after fixing that, trjconv's per-molecule wrapping had
put the NS2B chain one lattice vector away from NS3 in 2 of 151 frames, which
threw the Cartesian fit by 3.2 nm and read as a 2.05 nm ligand excursion in a
frame where the ligand was still in contact with the protein at 0.26 nm.

Usage:
    python scripts/09o_pose_check.py --edge A_018__A_035 --ff gaff2
    python scripts/09o_pose_check.py --all
"""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "outputs" / "pmx_runs"
GMX = ROOT / ".local" / "gromacs-2025.6" / "bin" / "gmx"

# A pose difference below this is not worth acting on even when it is
# statistically resolved. 0.1 nm is half the 2 A that the docking and FEP
# literature treats as "the same pose"; at 0.1 nm the ligand has not changed
# which contacts it makes. Expressed in nm rather than in units of the
# within-state spread, so a tightly held ligand does not fail for being tightly
# held.
POSE_FLOOR_NM = 0.10
# Absolute check: the ligand must still touch the protein. A real heavy-atom
# contact is 0.3-0.4 nm; past 0.6 nm a water layer has come between them.
CONTACT_MAX_NM = 0.60
# How much of each trajectory to use. The first half is the approach to
# equilibrium, not the pose the switches start from.
SECOND_HALF = 0.5
# Frames 80 ps apart are correlated, so a plain standard error over frames
# understates the uncertainty. Errors come from block means instead.
N_BLOCKS = 10

NO_RECEPTOR = ("no receptor in this leg — a binding pose is not defined here. "
               "The water leg would need a ligand conformer check instead, "
               "which this does not do")


def run_gmx(args: list[str], stdin: str = "") -> None:
    p = subprocess.run([str(GMX)] + args, input=stdin,
                       capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"gmx {' '.join(args[:2])} failed:\n{p.stderr[-1500:]}")


def hybrid_atom_states(itp: Path) -> tuple[set[str], set[str]]:
    """Ligand atom names real in state A, and real in state B.

    pmx types a dummy as `DUM_<type>` in the state where it does not exist.
    """
    real_a: set[str] = set()
    real_b: set[str] = set()
    in_atoms = False
    for line in itp.read_text().splitlines():
        s = line.strip()
        if s.startswith("["):
            if in_atoms:
                break
            in_atoms = "atoms" in s
            continue
        if not in_atoms or s.startswith(";"):
            continue
        f = s.split()
        if len(f) >= 11 and f[3] == "LIG":
            name, type_a, type_b = f[4], f[1], f[8]
            if not type_a.startswith("DUM"):
                real_a.add(name)
            if not type_b.startswith("DUM"):
                real_b.add(name)
    return real_a, real_b


def extract(legdir: Path, tmp: Path) -> dict | None:
    """PBC-corrected protein+ligand coordinates for em, eq0 and eq1.

    Uses the equilibration trajectories where they survive and the
    end-of-equilibration snapshots where the housekeeping has removed them.
    """
    tprs = {k: legdir / f"{k}.tpr" for k in ("em", "eq0", "eq1")}
    if not tprs["eq0"].exists():
        return None

    ndx = tmp / "sel.ndx"
    try:
        run_gmx(["select", "-s", str(tprs["eq0"]), "-on", str(ndx),
                 "-select", 'group "Protein" or resname LIG'])
    except RuntimeError as e:
        if "no such index group" in str(e):
            return {"no_receptor": True}
        raise
    if not ndx.exists():
        return None

    out: dict = {"traj": {}, "snap": {}}
    for state in ("eq0", "eq1"):
        if not tprs[state].exists():
            continue
        trr, gro = legdir / f"{state}.trr", legdir / f"{state}.gro"
        if trr.exists():
            dest = tmp / f"{state}.xtc"
            run_gmx(["trjconv", "-s", str(tprs[state]), "-f", str(trr),
                     "-n", str(ndx), "-o", str(dest), "-pbc", "cluster"],
                    "0\n0\n")
            out["traj"][state] = dest
        if gro.exists():
            dest = tmp / f"{state}.gro"
            run_gmx(["trjconv", "-s", str(tprs[state]), "-f", str(gro),
                     "-n", str(ndx), "-o", str(dest), "-pbc", "cluster"],
                    "0\n0\n")
            out["snap"][state] = dest
    if tprs["em"].exists() and (legdir / "em.gro").exists():
        dest = tmp / "em.gro"
        run_gmx(["trjconv", "-s", str(tprs["em"]), "-f", str(legdir / "em.gro"),
                 "-n", str(ndx), "-o", str(dest), "-pbc", "cluster"], "0\n0\n")
        out["snap"]["em"] = dest
    return out if out["snap"] else None


def block_err(x: np.ndarray, n_blocks: int = N_BLOCKS) -> float:
    """Standard error of the mean from block means, for correlated samples."""
    x = np.asarray(x)
    if len(x) < 2 * n_blocks:
        n_blocks = max(2, len(x) // 2)
    means = np.array([b.mean() for b in np.array_split(x, n_blocks) if len(b)])
    if len(means) < 2:
        return float("nan")
    return float(means.std(ddof=1) / np.sqrt(len(means)))


def assess_leg(legdir: Path) -> dict:
    import mdtraj as md

    itp = legdir / "lig_hybrid.itp"
    if not itp.exists():
        return {"status": "no hybrid topology on disk"}

    with tempfile.TemporaryDirectory(prefix="pose_") as td:
        tmp = Path(td)
        try:
            ex = extract(legdir, tmp)
        except RuntimeError as e:
            return {"status": f"gmx refused: {e}"}
        if ex is None:
            return {"status": "no comparable coordinates on disk"}
        if ex.get("no_receptor"):
            return {"status": NO_RECEPTOR}

        top_src = ex["snap"].get("eq0") or next(iter(ex["snap"].values()))
        top = md.load(str(top_src)).topology
        ca = np.array([a.index for a in top.atoms if a.name == "CA"])
        if len(ca) < 10:
            return {"status": NO_RECEPTOR}

        real_a, real_b = hybrid_atom_states(itp)

        def heavy(names: set[str]) -> np.ndarray:
            return np.array([a.index for a in top.atoms
                             if a.residue.name == "LIG" and a.name in names
                             and not a.name.startswith("H")], dtype=int)

        sel = {"A": heavy(real_a), "B": heavy(real_b),
               "common": heavy(real_a & real_b)}
        prot = np.array([a.index for a in top.atoms if a.residue.is_protein])
        if len(sel["common"]) < 3:
            return {"status": f"only {len(sel['common'])} ligand heavy atoms are "
                              f"real in both states — too few to compare poses"}

        loaded = {k: md.load(str(v), top=str(top_src))
                  for k, v in ex["traj"].items()}
        snaps = {k: md.load(str(v)) for k, v in ex["snap"].items()}

        def rmsd(traj, ref, ref_frame: int, s: np.ndarray) -> np.ndarray:
            t = traj[:]
            t.superpose(ref, frame=ref_frame, atom_indices=ca, ref_atom_indices=ca)
            d = t.xyz[:, s, :] - ref.xyz[ref_frame, s, :]
            return np.sqrt((d ** 2).sum(-1).mean(-1))

        res: dict = {"ligand_heavy_atoms": {k: int(len(v)) for k, v in sel.items()},
                     "frames": {k: int(v.n_frames) for k, v in loaded.items()},
                     "flags": []}

        # --- question 1: is the ligand still in the site ---------------------
        for state in ("eq0", "eq1"):
            ref = loaded.get(state) or snaps.get(state)
            if ref is None:
                continue
            f = ref.n_frames - 1
            s = sel["A" if state == "eq0" else "B"]
            contact = float(np.linalg.norm(
                ref.xyz[f, s][:, None, :] - ref.xyz[f, prot][None, :, :],
                axis=-1).min())
            entry = {"contact_nm": round(contact, 3)}
            if "em" in snaps and snaps["em"].n_atoms == ref.n_atoms:
                entry["rmsd_to_placed_pose_nm"] = round(
                    float(rmsd(ref[f:f + 1], snaps["em"], 0, s)[0]), 3)
            res[state] = entry
            if contact > CONTACT_MAX_NM:
                res["flags"].append(
                    f"{state}: closest ligand-protein heavy-atom distance is "
                    f"{contact:.2f} nm — the ligand is no longer in contact with "
                    f"the receptor, so this leg is not measuring binding")

        # --- question 2: do the end states agree, against their own null ------
        if "eq0" in loaded and "eq1" in loaded:
            t0, t1 = loaded["eq0"], loaded["eq1"]
            ref_frame = t0.n_frames - 1
            # the reference is state A's last frame, so it is left out of the
            # within-state set: comparing it with itself would contribute an
            # exact zero and bias the null downward.
            within = rmsd(t0[int(t0.n_frames * SECOND_HALF):ref_frame], t0,
                          ref_frame, sel["common"])
            between = rmsd(t1[int(t1.n_frames * SECOND_HALF):], t0, ref_frame,
                           sel["common"])
            diff = float(between.mean() - within.mean())
            err = float(np.hypot(block_err(between), block_err(within)))
            res["end_state_agreement"] = {
                "reference": "last frame of eq0",
                "frames_compared": [int(len(within)), int(len(between))],
                "within_state_A_nm": round(float(within.mean()), 3),
                "within_state_A_sd_nm": round(float(within.std()), 3),
                "between_states_nm": round(float(between.mean()), 3),
                "between_states_sd_nm": round(float(between.std()), 3),
                "excess_nm": round(diff, 3),
                "excess_err_nm": round(err, 3),
                "sigma": round(diff / err, 2) if err > 0 else None,
                "floor_nm": POSE_FLOOR_NM,
                "resolvable_nm": round(2 * err, 3),
            }
            if diff > POSE_FLOOR_NM and diff > 2 * err:
                res["flags"].append(
                    f"end states disagree on the pose: in state B the ligand sits "
                    f"{between.mean():.3f} nm from state A's reference, against "
                    f"{within.mean():.3f} nm within state A itself — an excess of "
                    f"{diff:.3f} +- {err:.3f} nm. A ddG between two binding modes "
                    f"is not a binding free energy difference, however healthy "
                    f"the work distributions look")
            elif 2 * err > POSE_FLOOR_NM:
                res["flags"].append(
                    f"end-state agreement is not resolved: these frames could "
                    f"hide a pose difference of up to {2 * err:.3f} nm, above the "
                    f"{POSE_FLOOR_NM} nm that would matter. Agreement here is not "
                    f"evidence of a shared pose")
        elif "eq0" in snaps and "eq1" in snaps:
            r = rmsd(snaps["eq1"][-1:], snaps["eq0"], snaps["eq0"].n_frames - 1,
                     sel["common"])
            res["end_state_agreement"] = {
                "between_states_nm": round(float(r[0]), 3),
                "within_state_A_nm": None,
                "note": "snapshots only — the equilibration trajectories are "
                        "gone, so there is no within-state spread to read this "
                        "against. On the bridge edge that spread was 0.11-0.14 "
                        "nm, so a number of that size says nothing either way",
            }
    return res


def has_null(res: dict) -> bool:
    """Was this result measured against a within-state null?"""
    return (res.get("end_state_agreement") or {}).get("within_state_A_nm") is not None


def write_result(path: Path, res: dict) -> None:
    """Store a result, but never replace a stronger one with a weaker one.

    Running this again after the housekeeping has removed the equilibration
    trajectories yields the snapshot-only answer, which has no within-state null
    to read itself against. Writing that over a result that did have one loses
    a measurement that cannot be recovered without re-running the edge -- which
    is exactly what happened to A_002__A_020 on 2026-12-23 before this guard
    existed.
    """
    if path.exists() and not has_null(res):
        try:
            old = json.loads(path.read_text())
        except (OSError, ValueError):
            old = {}
        if has_null(old):
            res = dict(res)
            res["superseded_by_stored_result"] = (
                "a result measured against a within-state null is already on "
                "disk and was kept; this run had only the snapshots")
            old["also_seen_from_snapshots_only"] = res
            path.write_text(json.dumps(old, indent=2))
            return
    path.write_text(json.dumps(res, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge")
    ap.add_argument("--ff", default="gaff2")
    ap.add_argument("--replicate", type=int, default=1)
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()

    if not GMX.exists():
        raise SystemExit(f"no gmx at {GMX}")
    if args.all:
        targets = [(p.parts[-4], p.parts[-3], int(p.parts[-2][1:]))
                   for p in sorted(RUN_ROOT.glob("*/*/r*/edge_summary.json"))]
    elif args.edge:
        targets = [(args.edge, args.ff, args.replicate)]
    else:
        raise SystemExit("give --edge or --all")

    bad = 0
    for edge, ff, rep in targets:
        base = RUN_ROOT / edge / ff / f"r{rep}"
        print(f"\n{edge} [{ff}] r{rep}")
        for leg in ("complex", "water"):
            legdir = base / leg
            if not legdir.is_dir():
                continue
            res = assess_leg(legdir)
            if "status" in res:
                print(f"  {leg:8s}: {res['status']}")
                continue
            for state in ("eq0", "eq1"):
                if state in res:
                    e = res[state]
                    extra = (f", {e['rmsd_to_placed_pose_nm']:.3f} nm from the "
                             f"placed pose"
                             if "rmsd_to_placed_pose_nm" in e else "")
                    print(f"  {leg:8s} {state}: contact {e['contact_nm']:.3f} nm"
                          f"{extra}")
            a = res.get("end_state_agreement")
            if a and a.get("within_state_A_nm") is not None:
                print(f"  {leg:8s} end states: between {a['between_states_nm']:.3f} "
                      f"nm vs within-state {a['within_state_A_nm']:.3f} nm "
                      f"(excess {a['excess_nm']:+.3f} +- {a['excess_err_nm']:.3f} nm, "
                      f"{a['sigma']} sigma; "
                      f"{res['ligand_heavy_atoms']['common']} atoms real in both)")
            elif a:
                print(f"  {leg:8s} end states: {a['between_states_nm']:.3f} nm "
                      f"apart, no within-state null available")
            for f in res["flags"]:
                print(f"    ! {f}")
                bad += 1
            write_result(legdir / "pose_check.json", res)
    raise SystemExit(1 if bad else 0)


if __name__ == "__main__":
    main()

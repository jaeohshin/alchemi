#!/usr/bin/env python
"""
09a — Build the solvated complex and water legs for one pmx hybrid edge.

For an edge built by 08c this assembles, per leg:
    complex : receptor (Amber ff14SB) + hybrid ligand + TIP3P + 0.15 M NaCl
    water   : hybrid ligand + TIP3P + 0.15 M NaCl
then energy-minimises both. The output directories are what 09b runs.

Charge bridges
--------------
Edges are oriented A -> B with qA <= qB, so on a bridge the ligand *gains* +1.
Running that under PME against a neutralising background is an artifact, so one
Na+ is co-alchemically discharged alongside it:

    CoIon :  state A = Na+ (q = +1)   ->   state B = same LJ sphere, q = 0

Total system charge is then conserved in both end states. The co-ion's own free
energy does not need a separate correction because the *identical* transformation
is present in both the complex and the water leg, so it cancels in the double
difference dG(complex) - dG(water). Keeping the Na LJ parameters in state B (only
the charge is annihilated) avoids opening a spurious cavity.

Usage
  python scripts/09a_setup_pmx_edge.py --edge A_023__A_050 --ff gaff2
  python scripts/09a_setup_pmx_edge.py --edge A_052__A_052_q2 --ff gaff2
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GMX = ROOT / ".local" / "gromacs-2025.6" / "bin" / "gmx"
REC_DIR = ROOT / "data" / "prepared" / "receptor_ff14sb"
CFG_DIR = ROOT / "configs"
NET_DIR = ROOT / "outputs" / "network"
PARAM_DIR = ROOT / "outputs" / "ligands_param"
RUN_ROOT = ROOT / "outputs" / "pmx_runs"

CO_ION_ITP = """
[ moleculetype ]
; co-alchemical ion: Na+ in state A, neutral Na-sized LJ sphere in state B.
; Charge-conserving partner for a ligand that gains +1 from A to B.
; name  nrexcl
CoIon   1

[ atoms ]
; nr  type resnr residue atom cgnr   charge      mass  typeB  chargeB     massB
   1    Na     1      NA   NA    1  1.000000  22.98980     Na 0.000000  22.98980
"""


def run_gmx(args: list[str], cwd: Path, stdin_text: str | None = None) -> str:
    env = os.environ.copy()
    env.pop("GMXLIB", None)
    res = subprocess.run(
        [str(GMX)] + args, cwd=cwd, env=env, input=stdin_text, text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )
    if res.returncode != 0:
        raise RuntimeError(f"gmx {' '.join(args)} failed:\n{res.stdout[-3000:]}")
    return res.stdout


def merged_atomtypes(species_a: str, species_b: str, ff: str, hybrid_dir: Path) -> str:
    """Union of both end-state ligand atomtypes plus the pmx dummy types.

    merged.itp carries no [ atomtypes ] of its own and ffmerged.itp holds only the
    DUM_* types, so the A and B ligand atomtypes must both be present and
    de-duplicated by type name (they overlap heavily within a force field).
    """
    seen: set[str] = set()
    lines: list[str] = ["[ atomtypes ]"]
    sources = [
        PARAM_DIR / species_a / ff / "lig_atomtypes.itp",
        PARAM_DIR / species_b / ff / "lig_atomtypes.itp",
        hybrid_dir / "ffmerged.itp",
    ]
    for src in sources:
        for raw in src.read_text().splitlines():
            line = raw.strip()
            if not line or line.startswith(";") or line.startswith("["):
                continue
            name = line.split()[0]
            if name in seen:
                continue
            seen.add(name)
            lines.append(raw.rstrip())
    return "\n".join(lines) + "\n"


def merge_gro(rec_gro: Path, lig_gro: Path, out_gro: Path, title: str) -> None:
    rec = rec_gro.read_text().splitlines()
    lig = lig_gro.read_text().splitlines()
    n_rec, n_lig = int(rec[1]), int(lig[1])
    out = [title, f"{n_rec + n_lig:5d}", *rec[2:2 + n_rec], *lig[2:2 + n_lig], rec[2 + n_rec]]
    out_gro.write_text("\n".join(out) + "\n")


def count_molecule(top: Path, name: str) -> int:
    in_mols = False
    for raw in top.read_text().splitlines():
        s = raw.split(";")[0].strip()
        if s.startswith("["):
            in_mols = s.replace(" ", "").startswith("[molecules]")
            continue
        if in_mols and s:
            f = s.split()
            if len(f) == 2 and f[0] == name:
                return int(f[1])
    return 0


def split_off_co_ion(top: Path) -> None:
    """Convert the last NA of the NA block into a separate CoIon molecule.

    GROMACS requires [ molecules ] order to match the coordinate order, so the
    co-ion entry is placed immediately after the (now shorter) NA block; the
    atom it refers to is the last NA in the file, which is exactly where that
    boundary falls.
    """
    lines = top.read_text().splitlines()
    out: list[str] = []
    in_mols = False
    done = False
    for raw in lines:
        s = raw.split(";")[0].strip()
        if s.startswith("["):
            in_mols = s.replace(" ", "").startswith("[molecules]")
            out.append(raw)
            continue
        f = s.split()
        if in_mols and not done and len(f) == 2 and f[0] == "NA":
            n = int(f[1])
            if n < 1:
                raise RuntimeError("no NA ions available for the co-alchemical ion")
            if n - 1 > 0:
                out.append(f"NA                  {n - 1}")
            out.append("CoIon               1")
            done = True
            continue
        out.append(raw)
    if not done:
        raise RuntimeError("no NA entry found in [ molecules ]; cannot place co-ion")
    top.write_text("\n".join(out) + "\n")


def write_co_ion_restraint(work: Path) -> None:
    """Flat-bottom restraint keeping the co-alchemical ion out of the protein's
    electrostatic near field, written as an mdp fragment for 09b to append.

    Why the co-ion needs this
    -------------------------
    The co-alchemical ion only cancels in ddG = dG(complex) - dG(water) if its
    discharging free energy is the same in both legs. Unrestrained it is not: this
    protease carries chain charges of -6 and +5, so a free Na+ is electrostatically
    drawn to the negative face and discharges from a biased environment, while in
    the water leg it always sits in bulk. Near a -6 patch at 0.5 nm the screened
    potential is of order -11 kJ/mol per unit charge, against a ddG signal of
    -8.15 kJ/mol -- a first-order error, and one that is invisible afterwards: all
    four bridges would be biased the same way, and a cycle spanning both charge
    islands traverses one bridge forward and another backward, so a common bias
    cancels in the cycle and cycle closure cannot detect it.

    Why it is applied only to the complex leg
    -----------------------------------------
    The restraint is lambda-independent -- identical in state A and state B -- so
    whatever free energy it contributes is the same in both end states and cancels
    exactly within that leg's dG, including the entropy of confining the ion to a
    sub-volume. It is therefore legitimate to restrain one leg and not the other.
    Its only job is to exclude protein-surface configurations, which have no
    counterpart in the water leg; the water leg has no protein and needs nothing.

    Geometry, measured rather than assumed
    --------------------------------------
    Distance from the LIGAND is a poor coordinate here: measured on this system,
    even 3.8-4.0 nm from the ligand, 10.8% of solvent positions are still within
    1.0 nm of protein (5th percentile 0.84 nm), because the protein is not
    spherical about the ligand (median extent 1.94 nm, max 3.40 nm). The restraint
    is therefore referenced to the protein centre of mass.

    A spherical exclusion guarantees a separation of only (R_min - max_extent), so
    guaranteeing 1.0 nm everywhere would need R_min = max_extent + 1.0 = 4.14 nm.
    That exceeds the minimum-image limit of this box (half the shortest lattice
    translation, 3.98 nm at -d 1.3), where a distance stops being well defined. So
    1 nm cannot be guaranteed in a box of this size; R_min = max_extent + 0.5 nm
    is used, which measures as ~1.2 nm typical separation with rare ~0.5 nm
    excursions -- a large improvement on an unrestrained, actively attracted ion.
    Verify the realised distribution afterwards with 09f; do not assume it held.
    """
    import numpy as np

    gro = work / "solv_ions.gro"
    lines = gro.read_text().splitlines()
    n = int(lines[1])
    resn, names, xyz = [], [], []
    for l in lines[2:2 + n]:
        resn.append(l[5:10].strip())
        names.append(l[10:15].strip())
        xyz.append((float(l[20:28]), float(l[28:36]), float(l[36:44])))
    xyz = np.array(xyz)
    resn = np.array(resn)

    prot = ~np.isin(resn, ["SOL", "NA", "CL", "LIG"])
    if not prot.any():
        return
    pcom = xyz[prot].mean(axis=0)
    extent = float(np.linalg.norm(xyz[prot] - pcom, axis=1).max())

    # box: minimum-image distances are only well defined out to half the
    # shortest lattice translation
    f = [float(x) for x in lines[2 + n].split()]
    while len(f) < 9:
        f.append(0.0)
    H = np.array([[f[0], f[3], f[4]], [f[5], f[1], f[6]], [f[7], f[8], f[2]]]).T
    import itertools
    tr = [np.linalg.norm(H @ np.array(v))
          for v in itertools.product((-1, 0, 1), repeat=3) if any(v)]
    max_meaningful = min(tr) / 2.0

    r_min = extent + 0.5
    capped = False
    if r_min > max_meaningful - 0.2:
        r_min = max_meaningful - 0.2
        capped = True

    # the co-ion is the last NA-named atom; split_off_co_ion kept coordinate order
    na_idx = [i for i, (r, a) in enumerate(zip(resn, names)) if r == "NA"]
    if not na_idx:
        return
    co = na_idx[-1] + 1                      # 1-based for the index file

    with (work / "index.ndx").open("a") as fh:
        fh.write(f"\n[ CoIon ]\n{co}\n")

    (work / "pull_coion.mdp").write_text(
        "; ---- co-alchemical ion restraint (written by 09a) ----\n"
        "; Flat-bottom: zero force while the ion is further than pull-coord1-init\n"
        "; from the protein centre of mass, harmonic only if it comes closer.\n"
        f"; protein extent from COM = {extent:.3f} nm; minimum-image limit = "
        f"{max_meaningful:.3f} nm{'; CAPPED by that limit' if capped else ''}\n"
        "; lambda-independent, so it cancels within this leg's dG.\n"
        "pull                    = yes\n"
        "pull-ngroups            = 2\n"
        "pull-ncoords            = 1\n"
        "pull-group1-name        = Protein\n"
        "pull-group2-name        = CoIon\n"
        "; the protein spans more than half the box, so its COM must be referenced\n"
        "; to the previous step rather than to a single wrapped atom\n"
        "pull-pbc-ref-prev-step-com = yes\n"
        "pull-coord1-type        = flat-bottom-high\n"
        "pull-coord1-geometry    = distance\n"
        "pull-coord1-groups      = 1 2\n"
        "pull-coord1-dim         = Y Y Y\n"
        "pull-coord1-start       = no\n"
        f"pull-coord1-init        = {r_min:.3f}\n"
        "pull-coord1-k           = 1000\n"
        "pull-nstxout            = 0\n"
        "pull-nstfout            = 0\n"
    )
    print(f"  [complex] co-ion restraint: flat-bottom below {r_min:.2f} nm from "
          f"protein COM (extent {extent:.2f}, min-image limit {max_meaningful:.2f}"
          f"{', capped' if capped else ''}), co-ion atom {co}")


def setup_leg(edge: dict, ff: str, leg: str, force: bool,
              box_d: float | None = None, coion_restraint: bool = False,
              replicate: int = 1, minimise_end_states: bool = True,
              place_site_water: str | None = None) -> Path:
    edge_id = edge["edge_id"]
    a, b = edge["species_A"], edge["species_B"]
    is_bridge = int(edge["is_charge_bridge"])
    hybrid_dir = NET_DIR / "hybrids" / edge_id / ff
    work = RUN_ROOT / edge_id / ff / f"r{replicate}" / leg

    if work.exists():
        if not force:
            print(f"  [{leg}] exists, skipping (use --force to rebuild)")
            return work
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)

    # ---- topology pieces ----
    (work / "lig_atomtypes.itp").write_text(merged_atomtypes(a, b, ff, hybrid_dir))
    shutil.copy2(hybrid_dir / "merged.itp", work / "lig_hybrid.itp")
    if is_bridge:
        (work / "coion.itp").write_text(CO_ION_ITP)

    includes = ['#include "amber14sbmut.ff/forcefield.itp"', '#include "lig_atomtypes.itp"']
    mols = []
    if leg == "complex":
        for fn in ("topol_Protein_chain_A.itp", "topol_Protein_chain_B.itp",
                   "posre_Protein_chain_A.itp", "posre_Protein_chain_B.itp"):
            shutil.copy2(REC_DIR / fn, work / fn)
        includes += ['#include "topol_Protein_chain_A.itp"',
                     '#include "topol_Protein_chain_B.itp"']
        mols += [("Protein_chain_A", 1), ("Protein_chain_B", 1)]
    includes.append('#include "lig_hybrid.itp"')
    mols.append(("LIG", 1))
    if is_bridge:
        includes.append('#include "coion.itp"')
    includes += ['#include "amber14sbmut.ff/tip3p.itp"', '#include "amber14sbmut.ff/ions.itp"']

    mol_lines = "\n".join(f"{n:<20}{c}" for n, c in mols)
    (work / "topol.top").write_text(
        f"; pmx hybrid edge {edge_id} ({ff}, {leg} leg)\n"
        + "\n".join(includes)
        + f"\n\n[ system ]\n{edge_id}_{ff}_{leg}\n\n[ molecules ]\n; Compound        #mols\n"
        + mol_lines + "\n"
    )

    # ---- coordinates: mergedA.pdb is already in the pocket frame ----
    run_gmx(["editconf", "-f", str(hybrid_dir / "mergedA.pdb"), "-o", "lig.gro"], cwd=work)
    # Solvent buffer. Petrov et al. JCTC 2024 (doi:10.1021/acs.jctc.3c00757) find
    # charge-change free energies are box-size independent in a NEUTRAL box once
    # the solvent buffer exceeds 1 nm, which is why the co-alchemical ion makes an
    # analytical finite-size correction unnecessary -- but only if that 1 nm
    # actually holds during the run.
    #
    # It does not hold automatically: -d is applied to the energy-minimised solute,
    # and NPT equilibration then shrinks the box while the solute rotates and
    # drifts. Measured on A_052__A_052_q2 built with -d 1.0, the complex leg
    # realised only 0.874 nm (lambda=0) and 0.841 nm (lambda=1) over 12 ns --
    # below the threshold it was built to meet. Verify the realised value with
    # scripts/09e_check_finite_size.py; do not assume it from -d.
    #
    # The reference protocol (Gapsys 2020) builds every box with at least 1.5 nm
    # to the walls, for both legs and regardless of whether the net charge
    # changes. Matching it everywhere also keeps the network internally
    # consistent, which matters more than the saving: two edges in one cycle
    # built differently would corrupt cycle closure in a way no diagnostic can
    # tell apart from a sampling problem. Measured on A_052__A_052_q2, -d 1.5
    # realises 1.28-1.37 nm, comfortably over the 1 nm threshold.
    if box_d is None:
        box_d = 1.5
    if leg == "complex":
        merge_gro(REC_DIR / "receptor_ff14sb.gro", work / "lig.gro",
                  work / "init.gro", f"DENV2 NS2B-NS3 + hybrid {edge_id}")
        box = ["editconf", "-f", "init.gro", "-o", "boxed.gro", "-c",
               "-d", f"{box_d}", "-bt", "dodecahedron"]
    else:
        box = ["editconf", "-f", "lig.gro", "-o", "boxed.gro", "-c",
               "-d", f"{box_d}", "-bt", "dodecahedron"]
    print(f"  [{leg}] solvent buffer -d {box_d} nm")
    run_gmx(box, cwd=work)

    run_gmx(["solvate", "-cp", "boxed.gro", "-cs", "spc216.gro", "-o", "solvated.gro",
             "-p", "topol.top"], cwd=work)

    # Put a water in a named conserved site, between solvate and genion. Here and
    # not later because at this point the only waters present are solvate's, so
    # "the nearest bulk water" is unambiguous, and because this structure is the
    # one BOTH end states are built from -- which is what makes the placement
    # identical in state A and state B by construction. Ben-Shalom et al. 2020
    # raised hysteresis 7-fold by placing different waters for the two ligands of
    # an edge; 09t's docstring carries the rest of the reasoning.
    if place_site_water and leg == "complex":
        rc = subprocess.call(
            [sys.executable, "-I", str(Path(__file__).with_name("09t_place_site_water.py")),
             "--gro", str(work / "solvated.gro"), "--site", place_site_water])
        if rc not in (0, 3):
            raise SystemExit(f"09t failed with {rc}; refusing to build on it")
        # Leave a record the run summary can pick up. The two runs that used
        # this option before 2026-12-24 (A_018__A_035 r11 and r12) carry no
        # trace of it in their own files; the only evidence is a command line
        # in a campaign log on the computing site.
        (work / "site_water.json").write_text(json.dumps(
            {"site": place_site_water, "09t_exit_code": rc}) + "\n")

    run_gmx(["grompp", "-f", str(CFG_DIR / "ions.mdp"), "-c", "solvated.gro",
             "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "2"], cwd=work)
    run_gmx(["genion", "-s", "ions.tpr", "-o", "solv_ions.gro", "-p", "topol.top",
             "-pname", "NA", "-nname", "CL", "-neutral", "-conc", "0.15"],
            cwd=work, stdin_text="SOL\n")

    if is_bridge:
        n_na = count_molecule(work / "topol.top", "NA")
        print(f"  [{leg}] charge bridge: {n_na} NA present, converting 1 -> CoIon")
        split_off_co_ion(work / "topol.top")

    # ---- index groups for temperature coupling ----
    if leg == "complex":
        ndx_cmd = '"Protein" | "LIG"\nq\n'
    else:
        ndx_cmd = 'q\n'
    run_gmx(["make_ndx", "-f", "solv_ions.gro", "-o", "index.ndx"], cwd=work,
            stdin_text=ndx_cmd)

    if is_bridge and leg == "complex" and coion_restraint:
        write_co_ion_restraint(work)

    # ---- energy minimisation (also the first real test that the topology is sane) ----
    run_gmx(["grompp", "-f", str(CFG_DIR / "em.mdp"), "-c", "solv_ions.gro",
             "-p", "topol.top", "-o", "em.tpr", "-maxwarn", "2"], cwd=work)
    run_gmx(["mdrun", "-deffnm", "em", "-ntmpi", "1", "-ntomp", "8"], cwd=work)

    epot, fmax = read_em_log(work / "em.log")
    n_atoms = int((work / "em.gro").read_text().splitlines()[1])
    print(f"  [{leg}] EM done: {n_atoms} atoms, Epot = {epot}, Fmax = {fmax}")

    if minimise_end_states:
        minimise_state_b(work, leg)
    return work


def read_em_log(log: Path) -> tuple[str | None, str | None]:
    epot = fmax = None
    for line in log.read_text().splitlines():
        if "Potential Energy" in line:
            epot = line.split("=")[-1].strip()
        if "Maximum force" in line:
            fmax = line.split("=")[-1].strip().split()[0]
    return epot, fmax


# The free-energy block appended to em.mdp for the state-B minimisation. The
# soft-core settings must be the ones the equilibration will use, or the
# structure would be minimised on a different potential from the one it is
# then simulated on -- they are copied from configs/pmx_eq.mdp.
B_STATE_EM = """
; ---- appended by 09a --minimise-end-states: minimise state B, not state A ----
free-energy             = yes
init-lambda             = 1
delta-lambda            = 0
sc-alpha                = 0.3
sc-coul                 = yes
sc-power                = 1
sc-sigma                = 0.25
nstdhdl                 = 0
"""


def minimise_state_b(work: Path, leg: str) -> None:
    """Minimise the hybrid topology a second time at lambda = 1, writing em1.gro.

    The default minimisation runs with free-energy = no, which means GROMACS
    evaluates state A only: every atom that is a dummy in A but real in B keeps
    whatever geometry the ligand transformation gave it, relaxed against an
    interaction that is switched off.  The equilibration at lambda = 1 is then
    handed that structure and has to start state B from it.  Measured on
    A_029__A_033 that is fatal (Constraint error in algorithm Lincs at step 0,
    T = 1.9e6 K), and the state-A minimisation cannot see it: Fmax came out
    472.36 against 472.58 for an edge that runs fine.

    This leaves em.gro exactly as it was -- state A's starting structure is
    unchanged, bit for bit -- and adds em1.gro beside it.  09b uses em1.gro for
    eq1 when it exists and falls back to em.gro when it does not, so runs built
    before this flag existed are untouched.
    """
    (work / "em_stateB.mdp").write_text(
        (CFG_DIR / "em.mdp").read_text().rstrip() + "\n" + B_STATE_EM)
    run_gmx(["grompp", "-f", "em_stateB.mdp", "-c", "em.gro", "-r", "em.gro",
             "-p", "topol.top", "-o", "em1.tpr", "-maxwarn", "2"], cwd=work)
    run_gmx(["mdrun", "-deffnm", "em1", "-ntmpi", "1", "-ntomp", "8"], cwd=work)
    epot, fmax = read_em_log(work / "em1.log")
    print(f"  [{leg}] state-B EM done: Epot = {epot}, Fmax = {fmax} "
          f"-> em1.gro (eq1 will start from this, not em.gro)")


def add_state_b_em(edge_id: str, ff: str, replicate: int, leg: str) -> None:
    """Add em1.gro to a setup that already exists, without rebuilding it.

    Only safe before equilibration starts.  09b puts the name of the structure
    eq1 began from into eq1.params.json, and a run that acquires an em1.gro
    after the fact no longer matches it, so the equilibration is discarded and
    repeated.  That is the correct behaviour -- the old structure really is the
    wrong one -- but it is not what anyone wants applied to a run in flight, so
    this refuses rather than deciding for them.
    """
    work = RUN_ROOT / edge_id / ff / f"r{replicate}" / leg
    if not work.is_dir():
        print(f"  [{leg}] no directory at {work} -- nothing to add to")
        return
    if not (work / "em.gro").exists():
        print(f"  [{leg}] no em.gro -- this setup never finished; rebuild it")
        return
    if (work / "em1.gro").exists():
        print(f"  [{leg}] em1.gro already there, leaving it")
        return
    started = sorted(p.name for p in work.glob("eq*.params.json"))
    if started:
        print(f"  [{leg}] REFUSED: equilibration has started ({', '.join(started)}). "
              f"Adding em1.gro now would discard it. Let the run finish, or "
              f"rebuild the directory with --force.")
        return
    minimise_state_b(work, leg)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--edge", required=True)
    ap.add_argument("--ff", default="gaff2", choices=("gaff2", "openff230"))
    ap.add_argument("--leg", choices=("complex", "water"), action="append")
    ap.add_argument("--force", action="store_true", help="rebuild if the directory exists")
    ap.add_argument("--coion-restraint", action="store_true",
                    help="restrain the co-alchemical ion away from the protein. "
                         "OFF by default: measured on this system the bias it "
                         "removes is only -0.15 kJ/mol against a -8.15 kJ/mol "
                         "signal, because the protein's NET charge is -1 (chains "
                         "-6 and +5 nearly cancel) and 0.15 M salt screens the "
                         "rest. Worth enabling for a strongly net-charged "
                         "receptor or at low ionic strength.")
    ap.add_argument("--replicate", type=int, default=1, metavar="N",
                    help="which independent replicate to build (default 1). Each "
                         "gets its own directory and its own starting velocities, "
                         "so replicates are independent rather than repeats.")
    ap.add_argument("--box-d", type=float, default=None,
                    help="solvent buffer in nm passed to editconf -d; default "
                         "1.0 complex / 1.2 water, widened to 1.3 / 1.4 for "
                         "charge bridges (see 09e_check_finite_size.py)")
    ap.add_argument("--no-minimise-end-states", action="store_false",
                    dest="minimise_end_states",
                    help="do NOT minimise state B; write only em.gro, as every "
                         "run before 2026-12-24 did. ON by default since then. "
                         "The default minimisation runs free-energy = no, so "
                         "GROMACS evaluates state A alone and the atoms that are "
                         "dummies in A contribute nothing to the energy or the "
                         "force wherever they sit: state A's Fmax cannot see a "
                         "state-B clash, and more state-A minimisation cannot "
                         "remove one. Measured: the edge that dies and an edge "
                         "that runs fine come out of it at Fmax 472.36 and "
                         "472.58. Use this only to reproduce an old run.")
    ap.add_argument("--add-state-b-em", action="store_true",
                    help="do not build anything: for a directory that already "
                         "exists, run the state-B minimisation and add em1.gro "
                         "beside the em.gro that is already there, which is left "
                         "untouched bit for bit. This is how a setup built "
                         "before 2026-12-24 is brought up to the current default "
                         "without --force, which would rebuild the box and "
                         "re-place every water and ion, giving a different "
                         "system. REFUSES a directory whose equilibration has "
                         "already started: 09b records which structure eq1 began "
                         "from, so acquiring an em1.gro mid-run correctly "
                         "discards that equilibration.")
    ap.add_argument("--place-site-water", default=None, metavar="SITE",
                    help="put one water into a named conserved site (C1) by "
                         "moving a bulk water there, after solvate and before "
                         "genion, in the complex leg only. OFF by default, and "
                         "for the same reason as --minimise-end-states: it "
                         "changes the structure every equilibration starts from, "
                         "so a run made with it is not comparable with the 18 "
                         "already finished. gmx solvate leaves this site empty "
                         "in every structure checked (nearest water 5.9 A), and "
                         "Behera et al. 2025 measured it placing binding-site "
                         "crystal waters correctly only 29 +- 16%% of the time. "
                         "Here to be measured, not yet to be adopted.")
    args = ap.parse_args()

    edges = {r["edge_id"]: r for r in csv.DictReader((NET_DIR / "edges.csv").open())}
    if args.edge not in edges:
        raise SystemExit(f"unknown edge {args.edge}")
    edge = edges[args.edge]
    legs = args.leg or ["complex", "water"]

    print(f"edge {args.edge} [{args.ff}]  qA={edge['qA']} qB={edge['qB']}  "
          f"charge_bridge={edge['is_charge_bridge']}")

    if args.add_state_b_em:
        for leg in legs:
            add_state_b_em(args.edge, args.ff, args.replicate, leg)
        return

    for leg in legs:
        setup_leg(edge, args.ff, leg, args.force, args.box_d,
                  args.coion_restraint, replicate=args.replicate,
                  minimise_end_states=args.minimise_end_states,
                  place_site_water=args.place_site_water)


if __name__ == "__main__":
    main()

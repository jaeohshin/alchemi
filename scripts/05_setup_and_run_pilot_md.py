#!/usr/bin/env python3
"""
Assemble solvated/ionized GROMACS 2025.6 receptor-ligand complex (Amber ff14SB + TIP3P,
0.15 M NaCl) for a parameterized ligand directory (GAFF2 or OpenFF 2.2.1) and optionally
run EM -> 100 ps NVT -> 200 ps NPT -> 10 ns Production MD on the RTX 4090.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
GMX = ROOT_DIR / ".local" / "gromacs-2025.6" / "bin" / "gmx"
REC_DIR = ROOT_DIR / "data" / "prepared" / "receptor_ff14sb"
CFG_DIR = ROOT_DIR / "configs"


def run_gmx(args: list[str], cwd: Path, stdin_text: str | None = None) -> str:
    env = os.environ.copy()
    env.pop("GMXLIB", None)
    cmd = [str(GMX)] + args
    res = subprocess.run(
        cmd,
        cwd=cwd,
        env=env,
        input=stdin_text,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({' '.join(cmd)}):\n{res.stdout[-3000:]}")
    return res.stdout


def merge_gro(rec_gro: Path, lig_gro: Path, out_gro: Path) -> None:
    rec_lines = rec_gro.read_text().splitlines()
    lig_lines = lig_gro.read_text().splitlines()
    n_rec = int(rec_lines[1].strip())
    n_lig = int(lig_lines[1].strip())
    rec_atoms = rec_lines[2 : 2 + n_rec]
    lig_atoms = lig_lines[2 : 2 + n_lig]
    box_line = rec_lines[2 + n_rec]

    merged = [
        "DENV-2 NS2B-NS3 (Amber ff14SB) + Ligand complex",
        f"{n_rec + n_lig:5d}",
        *rec_atoms,
        *lig_atoms,
        box_line,
    ]
    out_gro.write_text("\n".join(merged) + "\n")


def setup_complex(state: str, ff: str, work_dir: Path) -> None:
    lig_dir = ROOT_DIR / "outputs" / "ligands_param" / state / ff
    if not (lig_dir / "lig.itp").exists():
        raise FileNotFoundError(f"Missing {lig_dir / 'lig.itp'}")

    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    # Copy receptor & ligand topology includes
    for fn in [
        "topol_Protein_chain_A.itp",
        "topol_Protein_chain_B.itp",
        "posre_Protein_chain_A.itp",
        "posre_Protein_chain_B.itp",
    ]:
        shutil.copy2(REC_DIR / fn, work_dir / fn)
    for fn in ["lig_atomtypes.itp", "lig.itp", "posre_lig.itp", "lig.gro", "lig.pdb"]:
        shutil.copy2(lig_dir / fn, work_dir / fn)

    merge_gro(REC_DIR / "receptor_ff14sb.gro", work_dir / "lig.gro", work_dir / "complex_init.gro")

    topol_text = f"""; DENV-2 NS2B-NS3 + {state} ({ff}) topology
#include "amber14sbmut.ff/forcefield.itp"
#include "lig_atomtypes.itp"

#include "topol_Protein_chain_A.itp"
#include "topol_Protein_chain_B.itp"
#include "lig.itp"

#include "amber14sbmut.ff/tip3p.itp"
#ifdef POSRES_WATER
[ position_restraints ]
   1    1       1000       1000       1000
#endif

#include "amber14sbmut.ff/ions.itp"

[ system ]
DENV2_NS2B_NS3_{state}_{ff}

[ molecules ]
; Compound        #mols
Protein_chain_A     1
Protein_chain_B     1
LIG                 1
"""
    (work_dir / "topol.top").write_text(topol_text)

    print(f"[{state}/{ff}] editconf + solvate + genion (0.15 M NaCl)...")
    run_gmx(
        ["editconf", "-f", "complex_init.gro", "-o", "boxed.gro", "-c", "-d", "1.0", "-bt", "dodecahedron"],
        cwd=work_dir,
    )
    run_gmx(
        ["solvate", "-cp", "boxed.gro", "-cs", "spc216.gro", "-o", "solvated.gro", "-p", "topol.top"],
        cwd=work_dir,
    )
    run_gmx(
        ["grompp", "-f", str(CFG_DIR / "ions.mdp"), "-c", "solvated.gro", "-p", "topol.top", "-o", "ions.tpr"],
        cwd=work_dir,
    )
    run_gmx(
        [
            "genion",
            "-s",
            "ions.tpr",
            "-o",
            "solv_ions.gro",
            "-p",
            "topol.top",
            "-pname",
            "NA",
            "-nname",
            "CL",
            "-neutral",
            "-conc",
            "0.15",
        ],
        cwd=work_dir,
        stdin_text="SOL\n",
    )

    # Create index group Protein_LIG and Water_and_ions
    # In standard make_ndx: "Protein" | "LIG" creates group Protein_LIG
    run_gmx(
        ["make_ndx", "-f", "solv_ions.gro", "-o", "index.ndx"],
        cwd=work_dir,
        stdin_text='"Protein" | "LIG"\nq\n',
    )

    print(f"[{state}/{ff}] Running Steepest-Descent Energy Minimization...")
    run_gmx(
        ["grompp", "-f", str(CFG_DIR / "em.mdp"), "-c", "solv_ions.gro", "-p", "topol.top", "-o", "em.tpr"],
        cwd=work_dir,
    )
    run_gmx(["mdrun", "-deffnm", "em", "-ntmpi", "1", "-ntomp", "16"], cwd=work_dir)
    for line in (work_dir / "em.log").read_text().splitlines():
        if any(k in line for k in ("Steepest Descents", "Potential Energy", "Maximum force")):
            print("  ", line)


def run_equil_and_prod(
    state: str,
    ff: str,
    work_dir: Path,
    nsteps_prod: int | None = None,
    ntomp: int = 8,
) -> None:
    ntomp_s = str(ntomp)
    print(f"[{state}/{ff}] Running 100 ps NVT equilibration on RTX 4090 (ntomp={ntomp_s})...")
    run_gmx(
        [
            "grompp",
            "-f",
            str(CFG_DIR / "nvt.mdp"),
            "-c",
            "em.gro",
            "-r",
            "em.gro",
            "-p",
            "topol.top",
            "-n",
            "index.ndx",
            "-o",
            "nvt.tpr",
        ],
        cwd=work_dir,
    )
    run_gmx(
        [
            "mdrun",
            "-deffnm",
            "nvt",
            "-ntmpi",
            "1",
            "-ntomp",
            ntomp_s,
            "-nb",
            "gpu",
            "-pme",
            "gpu",
            "-bonded",
            "gpu",
            "-update",
            "gpu",
        ],
        cwd=work_dir,
    )

    print(f"[{state}/{ff}] Running 200 ps NPT equilibration on RTX 4090...")
    run_gmx(
        [
            "grompp",
            "-f",
            str(CFG_DIR / "npt_eq.mdp"),
            "-c",
            "nvt.gro",
            "-r",
            "nvt.gro",
            "-t",
            "nvt.cpt",
            "-p",
            "topol.top",
            "-n",
            "index.ndx",
            "-o",
            "npt.tpr",
        ],
        cwd=work_dir,
    )
    run_gmx(
        [
            "mdrun",
            "-deffnm",
            "npt",
            "-ntmpi",
            "1",
            "-ntomp",
            ntomp_s,
            "-nb",
            "gpu",
            "-pme",
            "gpu",
            "-bonded",
            "gpu",
            "-update",
            "gpu",
        ],
        cwd=work_dir,
    )

    prod_mdp = CFG_DIR / "md_pilot_10ns.mdp"
    if nsteps_prod is not None:
        custom_mdp = work_dir / "md_prod_custom.mdp"
        txt = prod_mdp.read_text()
        lines = [
            f"nsteps                  = {nsteps_prod}" if l.strip().startswith("nsteps") else l
            for l in txt.splitlines()
        ]
        custom_mdp.write_text("\n".join(lines) + "\n")
        prod_mdp = custom_mdp

    print(f"[{state}/{ff}] Running NPT Production MD on RTX 4090...")
    run_gmx(
        [
            "grompp",
            "-f",
            str(prod_mdp),
            "-c",
            "npt.gro",
            "-t",
            "npt.cpt",
            "-p",
            "topol.top",
            "-n",
            "index.ndx",
            "-o",
            "prod.tpr",
        ],
        cwd=work_dir,
    )
    run_gmx(
        [
            "mdrun",
            "-deffnm",
            "prod",
            "-ntmpi",
            "1",
            "-ntomp",
            ntomp_s,
            "-nb",
            "gpu",
            "-pme",
            "gpu",
            "-bonded",
            "gpu",
            "-update",
            "gpu",
        ],
        cwd=work_dir,
    )
    for line in (work_dir / "prod.log").read_text().splitlines():
        if "Performance:" in line or "Wall t (s)" in line:
            print("  ", line)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--state", required=True, choices=["A_027_q2", "A_027_q1"])
    parser.add_argument("--ff", required=True, choices=["gaff2", "openff230"])
    parser.add_argument("--em-only", action="store_true")
    parser.add_argument("--skip-setup", action="store_true")
    parser.add_argument("--nsteps-prod", type=int, default=None)
    parser.add_argument("--ntomp", type=int, default=6)
    args = parser.parse_args()

    work_dir = ROOT_DIR / "outputs" / "pilot_md" / f"{args.state}_{args.ff}"
    if not args.skip_setup or not (work_dir / "em.gro").exists():
        setup_complex(args.state, args.ff, work_dir)
    if not args.em_only:
        run_equil_and_prod(
            args.state,
            args.ff,
            work_dir,
            nsteps_prod=args.nsteps_prod,
            ntomp=args.ntomp,
        )


if __name__ == "__main__":
    main()

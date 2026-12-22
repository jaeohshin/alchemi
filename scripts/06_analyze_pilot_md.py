#!/usr/bin/env python3
"""
Analyze 10 ns NPT pilot MD trajectories for A_027 (+2 vs +1, GAFF2 / OpenFF 2.2.1):
  1. Receptor NS3 core backbone RMSD & NS2B cofactor hairpin (Chain A) RMSD
  2. Ligand heavy-atom binding-pose RMSD (aligned on NS3 backbone, no ligand self-fit!)
  3. Key H-bond / salt-bridge distance distributions & occupancies (< 3.5 A)
  4. Water shell hydration (< 3.5 A) around isoindoline N1 and catalytic B:HIS51
Outputs JSON + Markdown table summary to outputs/pilot_md/pilot_md_summary.{json,md}.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import mdtraj as md
import numpy as np

ROOT_DIR = Path(__file__).resolve().parent.parent
GMX = ROOT_DIR / ".local" / "gromacs-2025.6" / "bin" / "gmx"
PILOT_ROOT = ROOT_DIR / "outputs" / "pilot_md"


def make_pbc_clean_xtc(run_dir: Path) -> tuple[Path, Path]:
    """Reassemble multi-chain Protein_chain_A + Protein_chain_B + LIG complex across PBC."""
    env = os.environ.copy()
    env.pop("GMXLIB", None)

    ref_pdb = run_dir / "em_pbc.pdb"
    nojump_xtc = run_dir / "prod_nojump.xtc"
    clean_xtc = run_dir / "prod_pbc.xtc"

    if ref_pdb.exists() and clean_xtc.exists():
        return ref_pdb, clean_xtc
    # Step 1: Remove PBC jumps relative to em.gro (where Chain A, Chain B, and LIG are together!)
    subprocess.run(
        [
            str(GMX),
            "trjconv",
            "-s",
            "prod.tpr",
            "-f",
            "em.gro",
            "-n",
            "index.ndx",
            "-o",
            str(ref_pdb),
            "-pbc",
            "nojump",
        ],
        cwd=run_dir,
        env=env,
        input="System\n",
        text=True,
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    subprocess.run(
        [
            str(GMX),
            "trjconv",
            "-s",
            "prod.tpr",
            "-f",
            "prod.xtc",
            "-n",
            "index.ndx",
            "-o",
            str(nojump_xtc),
            "-pbc",
            "nojump",
        ],
        cwd=run_dir,
        env=env,
        input="System\n",
        text=True,
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    # Step 2: Center on Protein_LIG and wrap solvent into compact dodecahedron around the intact complex
    subprocess.run(
        [
            str(GMX),
            "trjconv",
            "-s",
            "prod.tpr",
            "-f",
            str(nojump_xtc),
            "-n",
            "index.ndx",
            "-o",
            str(clean_xtc),
            "-pbc",
            "mol",
            "-ur",
            "compact",
            "-center",
        ],
        cwd=run_dir,
        env=env,
        input="Protein_LIG\nSystem\n",
        text=True,
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    nojump_xtc.unlink(missing_ok=True)
    return ref_pdb, clean_xtc


def find_lig_key_nitrogens(top: md.Topology, ref_frame: md.Trajectory) -> dict[str, int]:
    """Identify the 5 key ligand nitrogen indices by proximity to crystal reference coordinates."""
    # Crystal coordinates in nm (from ref_lig_A027.pdb / 10.0):
    targets_nm = {
        "N_amide": np.array([-4.3270, 1.8984, 0.2267]),
        "N1_isoindoline": np.array([-4.7850, 1.8429, 0.6138]),
        "N2_bz_NH": np.array([-3.7468, 1.9484, -0.0605]),
        "N3_exo_NH": np.array([-3.5980, 2.1339, -0.0832]),
        "N4_azetidine": np.array([-3.3730, 2.3549, 0.0176]),
    }
    lig_ns = [a.index for a in top.atoms if a.residue.name == "LIG" and a.element.symbol == "N"]
    # Note: editconf centered the complex, so align ligand heavy atoms by pairwise distance fingerprint
    # Better: identify by local covalent degree & ring membership or relative distances from Cl!
    lig_cl = [a.index for a in top.atoms if a.residue.name == "LIG" and a.name.upper().startswith("CL")][0]
    lig_o = [a.index for a in top.atoms if a.residue.name == "LIG" and a.name.upper().startswith("O")][0]

    pos = ref_frame.xyz[0]  # nm
    # Crystal distances (in nm) from Cl (-3.9181, 1.6748, -0.0675) and O (-4.3018, 2.1163, 0.1625):
    cl_ref = np.array([-3.9181, 1.6748, -0.0675])
    o_ref = np.array([-4.3018, 2.1163, 0.1625])

    out: dict[str, int] = {}
    for key, t_nm in targets_nm.items():
        d_cl_exp = np.linalg.norm(t_nm - cl_ref)
        d_o_exp = np.linalg.norm(t_nm - o_ref)
        best_idx = min(
            lig_ns,
            key=lambda idx: abs(np.linalg.norm(pos[idx] - pos[lig_cl]) - d_cl_exp)
            + abs(np.linalg.norm(pos[idx] - pos[lig_o]) - d_o_exp),
        )
        out[key] = best_idx
    return out


def analyze_run(run_dir: Path) -> dict:
    print(f"Analyzing {run_dir.name}...")
    ref_pdb, clean_xtc = make_pbc_clean_xtc(run_dir)
    ref = md.load(str(ref_pdb))
    traj = md.load(str(clean_xtc), top=ref.topology)
    top = ref.topology

    # Chain 0 = Chain A (NS2B: 40 residues, ACE49..NME88 -> resSeq 49..88)
    # Chain 1 = Chain B (NS3: 158 residues, ACE16..NME173 -> resSeq 16..173)
    ns3_bb = [
        a.index
        for a in top.atoms
        if a.residue.chain.index == 1
        and a.name in ("N", "CA", "C")
        and a.residue.name not in ("ACE", "NME")
    ]
    ns2b_bb = [
        a.index
        for a in top.atoms
        if a.residue.chain.index == 0
        and a.name in ("N", "CA", "C")
        and a.residue.name not in ("ACE", "NME")
    ]
    ns2b_hairpin_bb = [
        a.index
        for a in top.atoms
        if a.residue.chain.index == 0
        and 78 <= a.residue.resSeq <= 85
        and a.name in ("N", "CA", "C")
    ]
    lig_heavy = [
        a.index for a in top.atoms if a.residue.name == "LIG" and a.element.mass > 2.0
    ]

    # Compute water hydration BEFORE superposing (so periodic=True unitcell vectors remain unrotated!)
    water_o = [a.index for a in top.atoms if a.residue.is_water and a.element.symbol == "O"]
    lig_ns = find_lig_key_nitrogens(top, ref)
    n1_xyz_raw = traj.xyz[:, lig_ns["N1_isoindoline"], :][:, None, :]
    wo_xyz_raw = traj.xyz[:, water_o, :]
    d2_wat = np.sum((wo_xyz_raw - n1_xyz_raw) ** 2, axis=2)
    n_wat_3p5 = np.sum(d2_wat < (0.35**2), axis=1)

    # Superpose trajectory onto t=0 (post-restrained-NPT) NS3 protease core backbone
    ref0 = traj[0]
    traj.superpose(ref0, atom_indices=ns3_bb)

    def calc_rmsd_ang(indices: list[int]) -> np.ndarray:
        diff = traj.xyz[:, indices, :] - ref0.xyz[0, indices, :]
        return np.sqrt(np.mean(np.sum(diff * diff, axis=2), axis=1)) * 10.0  # Angstrom

    ns3_rmsd = calc_rmsd_ang(ns3_bb)
    ns2b_rmsd = calc_rmsd_ang(ns2b_bb)
    hairpin_rmsd = calc_rmsd_ang(ns2b_hairpin_bb)
    lig_rmsd = calc_rmsd_ang(lig_heavy)

    lig_ns = find_lig_key_nitrogens(top, ref)

    def res_atom(chain_idx: int, resseq: int, aname: str) -> int:
        for a in top.atoms:
            if a.residue.chain.index == chain_idx and a.residue.resSeq == resseq and a.name == aname:
                return a.index
        raise ValueError(f"Missing chain={chain_idx} resSeq={resseq} atom={aname}")

    pairs_spec = {
        "N4_azetidine...B:ASP129.OD": [
            (lig_ns["N4_azetidine"], res_atom(1, 129, "OD1")),
            (lig_ns["N4_azetidine"], res_atom(1, 129, "OD2")),
        ],
        "N4_azetidine...B:GLY159.O": [(lig_ns["N4_azetidine"], res_atom(1, 159, "O"))],
        "N2_bz_NH...B:PHE130.O": [(lig_ns["N2_bz_NH"], res_atom(1, 130, "O"))],
        "N3_exo_NH...B:ASP129.OD": [
            (lig_ns["N3_exo_NH"], res_atom(1, 129, "OD1")),
            (lig_ns["N3_exo_NH"], res_atom(1, 129, "OD2")),
        ],
        "N_amide...B:GLY151.O": [(lig_ns["N_amide"], res_atom(1, 151, "O"))],
        "N1_isoindoline...A:ASP81.O": [(lig_ns["N1_isoindoline"], res_atom(0, 81, "O"))],
        "N1_isoindoline...A:ASP81.OD": [
            (lig_ns["N1_isoindoline"], res_atom(0, 81, "OD1")),
            (lig_ns["N1_isoindoline"], res_atom(0, 81, "OD2")),
        ],
        "N1_isoindoline...A:GLY82.O": [(lig_ns["N1_isoindoline"], res_atom(0, 82, "O"))],
    }

    hb_stats = {}
    for label, plist in pairs_spec.items():
        d_nm = md.compute_distances(traj, plist, periodic=False)  # (n_frames, n_pairs)
        min_d_ang = np.min(d_nm, axis=1) * 10.0
        hb_stats[label] = {
            "mean_A": round(float(np.mean(min_d_ang)), 2),
            "std_A": round(float(np.std(min_d_ang)), 2),
            "occ_lt_3p5A_pct": round(float(np.mean(min_d_ang < 3.5) * 100.0), 1),
        }

    # Extract ns/day performance from prod.log
    ns_per_day = None
    if (run_dir / "prod.log").exists():
        for line in (run_dir / "prod.log").read_text().splitlines():
            if line.strip().startswith("Performance:"):
                ns_per_day = float(line.split()[1])

    return {
        "run": run_dir.name,
        "n_frames": int(traj.n_frames),
        "sim_time_ns": round(float(traj.time[-1] / 1000.0), 2),
        "ns_per_day": ns_per_day,
        "ns3_bb_rmsd_A": f"{np.mean(ns3_rmsd):.2f} ± {np.std(ns3_rmsd):.2f}",
        "ns2b_bb_rmsd_A": f"{np.mean(ns2b_rmsd):.2f} ± {np.std(ns2b_rmsd):.2f}",
        "ns2b_hairpin_78_85_rmsd_A": f"{np.mean(hairpin_rmsd):.2f} ± {np.std(hairpin_rmsd):.2f}",
        "lig_heavy_rmsd_A": f"{np.mean(lig_rmsd):.2f} ± {np.std(lig_rmsd):.2f}",
        "lig_heavy_rmsd_last5ns_A": f"{np.mean(lig_rmsd[len(lig_rmsd)//2:]):.2f} ± {np.std(lig_rmsd[len(lig_rmsd)//2:]):.2f}",
        "n1_waters_within_3p5A": f"{np.mean(n_wat_3p5):.2f} ± {np.std(n_wat_3p5):.2f}",
        "interactions": hb_stats,
    }


def main() -> None:
    runs = sorted(p.parent for p in PILOT_ROOT.glob("*/prod.xtc"))
    results = [analyze_run(r) for r in runs]
    out_json = PILOT_ROOT / "pilot_md_summary.json"
    out_json.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()

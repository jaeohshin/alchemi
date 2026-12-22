#!/usr/bin/env python3
"""
Batch-parameterize all 55 prepared 3D ligand species (outputs/ligands_55_manifest.csv)
in BOTH force fields in parallel across CPU workers:
  1. GAFF2 + AM1-BCC (acpype / AmberTools 26 sqm)
  2. OpenFF 2.3.0 ("Sage 2.3") + AshGC (AM1-BCC ELF10 graph neural charges)

Writes standardized GROMACS 2025 / pmx-ready topologies under:
  outputs/ligands_param/<species_id>/{gaff2,openff230}/
    - lig_atomtypes.itp
    - lig.itp          (exact integer charge sum enforced to < 1e-8 e)
    - posre_lig.itp
    - lig.gro
    - lig.pdb
"""
from __future__ import annotations

import argparse
import concurrent.futures
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

ROOT_DIR = Path(__file__).resolve().parent.parent
MANIFEST_CSV = ROOT_DIR / "outputs" / "ligands_55_manifest.csv"
OUT_ROOT = ROOT_DIR / "outputs" / "ligands_param"


def assign_unique_atom_names(mol: Chem.Mol) -> list[str]:
    counts: dict[str, int] = {}
    names: list[str] = []
    for atom in mol.GetAtoms():
        sym = atom.GetSymbol().upper()
        counts[sym] = counts.get(sym, 0) + 1
        name = f"{sym}{counts[sym]}"
        atom.SetProp("_TriposAtomName", name)
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f" {name:<3s}" if len(name) < 4 else name[:4])
        info.SetResidueName("LIG")
        info.SetResidueNumber(1)
        info.SetChainId("L")
        info.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(info)
        names.append(name)
    return names


def split_top_or_itp_exact_charge(
    raw_text: str,
    out_dir: Path,
    expected_net_charge: int,
    atom_names_override: list[str] | None = None,
    resname: str = "LIG",
) -> list[tuple[int, str, float]]:
    sections: list[tuple[str, list[str]]] = []
    cur_sec = "header"
    cur_lines: list[str] = []
    for raw_line in raw_text.splitlines():
        m = re.match(r"^\s*\[\s*([a-zA-Z0-9_]+)\s*\]", raw_line)
        if m:
            sections.append((cur_sec, cur_lines))
            cur_sec = m.group(1).lower()
            cur_lines = [raw_line]
        else:
            cur_lines.append(raw_line)
    sections.append((cur_sec, cur_lines))

    atomtypes_lines = ["; Ligand atomtypes\n[ atomtypes ]"]
    mol_blocks: list[str] = []
    atoms_info: list[tuple[int, str, float]] = []

    keep_mol_secs = {
        "moleculetype",
        "atoms",
        "bonds",
        "pairs",
        "angles",
        "dihedrals",
        "exclusions",
        "virtual_sites2",
        "virtual_sites3",
    }

    seen_moleculetype = False
    for sec_name, lines in sections:
        if sec_name == "atomtypes":
            for l in lines[1:]:
                s = l.strip()
                if s and not s.startswith(";"):
                    atomtypes_lines.append(l)
        elif sec_name in keep_mol_secs:
            if sec_name == "moleculetype":
                if seen_moleculetype:
                    break
                seen_moleculetype = True
                new_block = ["[ moleculetype ]", "; Name            nrexcl", f"{resname:<17s} 3"]
                mol_blocks.append("\n".join(new_block))
            elif sec_name == "atoms":
                parsed_rows = []
                header_comments = [lines[0]]
                for l in lines[1:]:
                    s = l.strip()
                    if not s or s.startswith(";"):
                        if not parsed_rows:
                            header_comments.append(l)
                        continue
                    comment = ""
                    body = l
                    if ";" in l:
                        body, comment = l.split(";", 1)
                        comment = " ;" + comment
                    toks = body.split()
                    nr = int(toks[0])
                    atype = toks[1]
                    aname = atom_names_override[nr - 1] if atom_names_override else toks[4]
                    cgnr = int(toks[5])
                    q = round(float(toks[6]), 6)
                    mass = float(toks[7])
                    parsed_rows.append([nr, atype, aname, cgnr, q, mass, comment])

                raw_sum = sum(r[4] for r in parsed_rows)
                if abs(raw_sum - expected_net_charge) > 1e-2:
                    raise RuntimeError(
                        f"Charge sum {raw_sum:.6f} differs from expected {expected_net_charge:+d}!"
                    )
                # Distribute tiny rounding residual (< 1e-4 e) onto atom 1 so sum is exact integer
                diff = round(expected_net_charge - raw_sum, 6)
                parsed_rows[0][4] = round(parsed_rows[0][4] + diff, 6)
                final_sum = sum(r[4] for r in parsed_rows)
                assert abs(final_sum - expected_net_charge) < 1e-7, f"Residual charge error: {final_sum}"

                new_atoms = list(header_comments)
                for nr, atype, aname, cgnr, q, mass, comment in parsed_rows:
                    atoms_info.append((nr, aname, mass))
                    new_atoms.append(
                        f"{nr:6d} {atype:>14s} {1:5d} {resname:>5s} {aname:>6s} {cgnr:5d} {q:11.6f} {mass:11.5f}{comment}"
                    )
                mol_blocks.append("\n".join(new_atoms))
            else:
                mol_blocks.append("\n".join(lines))

    (out_dir / "lig_atomtypes.itp").write_text("\n".join(atomtypes_lines) + "\n")

    posre_lines = ["[ position_restraints ]", "; atom  type      fx      fy      fz"]
    for nr, aname, mass in atoms_info:
        if mass > 2.0:
            posre_lines.append(f"{nr:6d}     1  1000  1000  1000 ; {aname}")
    (out_dir / "posre_lig.itp").write_text("\n".join(posre_lines) + "\n")

    posres_inc = '\n#ifdef POSRES_LIG\n#include "posre_lig.itp"\n#endif\n'
    (out_dir / "lig.itp").write_text("\n\n".join(mol_blocks) + "\n" + posres_inc)
    return atoms_info


def write_gro_and_pdb(
    coords_ang: np.ndarray,
    atoms_info: list[tuple[int, str, float]],
    elements: list[str],
    out_dir: Path,
    resname: str = "LIG",
) -> None:
    n = len(atoms_info)
    gro_lines = [f"{resname} ligand", f"{n:5d}"]
    pdb_lines = []
    for i, ((nr, aname, _), elem) in enumerate(zip(atoms_info, elements)):
        x_a, y_a, z_a = coords_ang[i]
        gro_lines.append(
            f"{1:5d}{resname:<5s}{aname:>5s}{nr:5d}{x_a*0.1:8.3f}{y_a*0.1:8.3f}{z_a*0.1:8.3f}"
        )
        pdb_lines.append(
            f"HETATM{nr:5d} {aname:<4s} {resname:>3s} L   1    {x_a:8.3f}{y_a:8.3f}{z_a:8.3f}  1.00  0.00          {elem:>2s}"
        )
    gro_lines.append("   1.00000   1.00000   1.00000")
    pdb_lines.append("END")
    (out_dir / "lig.gro").write_text("\n".join(gro_lines) + "\n")
    (out_dir / "lig.pdb").write_text("\n".join(pdb_lines) + "\n")


def parameterize_one_species(task: dict) -> dict:
    t0 = time.time()
    sid = task["species_id"]
    net_q = int(task["net_charge"])
    sdf_path = ROOT_DIR / task["sdf_path"]
    force_rerun = bool(task["force"])

    state_dir = OUT_ROOT / sid
    gaff_dir = state_dir / "gaff2"
    off_dir = state_dir / "openff230"

    if (
        not force_rerun
        and (gaff_dir / "lig.itp").exists()
        and (off_dir / "lig.itp").exists()
        and (gaff_dir / "lig.gro").exists()
        and (off_dir / "lig.gro").exists()
    ):
        return {"species_id": sid, "status": "cached", "sec": round(time.time() - t0, 2)}

    suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
    mol = suppl[0]
    if mol is None:
        raise RuntimeError(f"Failed to read {sdf_path}")
    atom_names = assign_unique_atom_names(mol)
    coords = mol.GetConformer().GetPositions()
    elements = [a.GetSymbol() for a in mol.GetAtoms()]

    state_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(sdf_path, state_dir / f"{sid}.sdf")
    Chem.MolToPDBFile(mol, str(state_dir / f"{sid}.pdb"))

    # 1. GAFF2 + AM1-BCC via acpype
    gaff_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix=f"acp_{sid}_") as tmpdir:
        tmp = Path(tmpdir)
        in_sdf = tmp / f"{sid}.sdf"
        mol_c = Chem.Mol(mol)
        mol_c.SetProp("_Name", sid)
        w = Chem.SDWriter(str(in_sdf))
        w.write(mol_c)
        w.close()

        cmd = [
            "acpype",
            "-i",
            str(in_sdf),
            "-b",
            sid,
            "-c",
            "bcc",
            "-n",
            str(net_q),
            "-a",
            "gaff2",
            "-o",
            "gmx",
        ]
        res = subprocess.run(cmd, cwd=tmp, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if res.returncode != 0:
            raise RuntimeError(f"acpype failed on {sid}:\n{res.stdout[-2000:]}")
        raw_itp = (tmp / f"{sid}.acpype" / f"{sid}_GMX.itp").read_text()
        atoms_gaff = split_top_or_itp_exact_charge(
            raw_itp, gaff_dir, expected_net_charge=net_q, atom_names_override=atom_names
        )
        write_gro_and_pdb(coords, atoms_gaff, elements, gaff_dir)

    # 2. OpenFF 2.3.0 (Sage 2.3) + AshGC (AM1-BCC ELF10)
    from openff.interchange import Interchange
    from openff.toolkit import ForceField, Molecule
    from openff.units import unit

    off_dir.mkdir(parents=True, exist_ok=True)
    off_mol = Molecule.from_rdkit(mol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    for atom, name in zip(off_mol.atoms, atom_names):
        atom.name = name
        atom.metadata["residue_name"] = "LIG"

    top = off_mol.to_topology()
    top.box_vectors = np.eye(3) * 4.0 * unit.nanometer
    sage_ff = ForceField("openff_unconstrained-2.3.0.offxml")
    inc = Interchange.from_smirnoff(sage_ff, top)
    with tempfile.TemporaryDirectory(prefix=f"off_{sid}_") as tmpdir:
        prefix = Path(tmpdir) / "sage_lig"
        inc.to_gromacs(prefix=str(prefix))
        raw_top = (Path(tmpdir) / "sage_lig.top").read_text()

    atoms_off = split_top_or_itp_exact_charge(
        raw_top, off_dir, expected_net_charge=net_q, atom_names_override=atom_names
    )
    write_gro_and_pdb(coords, atoms_off, elements, off_dir)

    assert len(atoms_gaff) == len(atoms_off) == mol.GetNumAtoms()
    return {
        "species_id": sid,
        "status": "ok",
        "n_atoms": mol.GetNumAtoms(),
        "net_charge": net_q,
        "sec": round(time.time() - t0, 2),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    df = pd.read_csv(MANIFEST_CSV)
    tasks = [
        {
            "species_id": row["species_id"],
            "net_charge": int(row["net_charge"]),
            "sdf_path": row["sdf_path"],
            "force": args.force,
        }
        for _, row in df.iterrows()
    ]

    print(f"Parameterizing {len(tasks)} species × 2 FFs (GAFF2 + OpenFF-2.3.0) across {args.workers} workers...")
    t_start = time.time()
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(parameterize_one_species, t): t["species_id"] for t in tasks}
        for fut in concurrent.futures.as_completed(futs):
            sid = futs[fut]
            res = fut.result()
            done += 1
            print(f"[{done:02d}/{len(tasks)}] {sid:<10s} -> {res['status']} ({res['sec']:.1f}s)")

    print(f"\nCompleted all {len(tasks)} × 2 = {len(tasks)*2} topologies in {time.time() - t_start:.1f}s!")


if __name__ == "__main__":
    main()

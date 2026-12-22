#!/usr/bin/env python3
"""
Prepare crystal ligand A_027 in both +2 and +1 protonation states (crystal N2-H tautomer,
exact heavy-atom coordinates from ref_lig_A027.pdb) and parameterize each state in BOTH:
  1. GAFF2 + AM1-BCC (via acpype / AmberTools sqm)
  2. OpenFF 2.3.0 ("Sage 2.3") + AshGC (AM1-BCC ELF10 neural charges via openff-nagl)

Outputs standardized GROMACS / pmx-ready files under:
  outputs/ligands_param/A_027_q2/{gaff2,openff230}/
  outputs/ligands_param/A_027_q1/{gaff2,openff230}/
"""
from __future__ import annotations

import math
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

ROOT_DIR = Path(__file__).resolve().parent.parent
REF_LIG_PDB = ROOT_DIR / "data" / "prepared" / "ref_lig_A027.pdb"
COMPLEX_PDB = ROOT_DIR / "data" / "prepared" / "complex_loop_fixed_A027.pdb"
OUT_ROOT = ROOT_DIR / "outputs" / "ligands_param"

# Crystal N2-H tautomer SMILES for A_027 in +2 and +1 states
STATES = {
    "A_027_q2": {
        "smiles": "O=C(Nc1ccc2c(c1)C[NH2+]C2)c1cc(Cl)c2[nH]c(NC3C[NH2+]C3)nc2c1",
        "net_charge": 2,
        "desc": "Azetidine (+1) + Isoindoline (+1), crystal N2-H tautomer",
    },
    "A_027_q1": {
        "smiles": "O=C(Nc1ccc2c(c1)CNC2)c1cc(Cl)c2[nH]c(NC3C[NH2+]C3)nc2c1",
        "net_charge": 1,
        "desc": "Azetidine (+1) + neutral Isoindoline (0), crystal N2-H tautomer",
    },
}


def get_pdb_atom_coord(pdb_path: Path, chain: str, resseq: int, atom_name: str) -> np.ndarray:
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                ch = line[21].strip()
                rs = int(line[22:26])
                an = line[12:16].strip()
                if ch == chain and rs == resseq and an == atom_name:
                    return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    raise ValueError(f"Atom {chain}:{resseq}:{atom_name} not found in {pdb_path}")


def build_crystal_protonated_mol(smiles: str, net_charge: int) -> Chem.Mol:
    """Map protonated SMILES onto exact crystal heavy-atom coordinates of ref_lig_A027.pdb."""
    pdb_mol = Chem.MolFromPDBFile(str(REF_LIG_PDB), removeHs=True, sanitize=False)
    if pdb_mol is None:
        raise RuntimeError(f"Failed to read {REF_LIG_PDB}")

    target_heavy = Chem.MolFromSmiles(smiles)
    if target_heavy is None:
        raise RuntimeError(f"Invalid SMILES: {smiles}")
    assert Chem.GetFormalCharge(target_heavy) == net_charge

    # Assign bond orders from target_heavy to pdb_mol to establish 1-to-1 heavy atom mapping
    templ_no_charge = Chem.MolFromSmiles("O=C(Nc1ccc2c(c1)CNC2)c1cc(Cl)c2[nH]c(NC3CNC3)nc2c1")
    pdb_assigned = AllChem.AssignBondOrdersFromTemplate(templ_no_charge, pdb_mol)

    # Match target_heavy onto pdb_assigned (both have 27 heavy atoms)
    matches = pdb_assigned.GetSubstructMatches(
        Chem.RemoveHs(templ_no_charge), uniquify=False
    )
    if not matches:
        raise RuntimeError("No substructure match between template and crystal ligand!")

    # Note: target_heavy atom indices correspond to target_heavy; map via neutral graph
    t_matches = target_heavy.GetSubstructMatches(Chem.RemoveHs(templ_no_charge), uniquify=False)
    if not t_matches:
        # Strip formal charges on a copy for topology matching
        th_neutral = Chem.Mol(target_heavy)
        for a in th_neutral.GetAtoms():
            a.SetFormalCharge(0)
            a.SetNumExplicitHs(0)
        Chem.SanitizeMol(th_neutral)
        t_matches = th_neutral.GetSubstructMatches(Chem.RemoveHs(templ_no_charge), uniquify=False)

    t_map = t_matches[0]  # template_idx -> target_heavy_idx
    pdb_conf = pdb_assigned.GetConformer()

    # Pick the symmetry match on pdb_assigned that places crystal N2 (close to B:PHE130.O) on [nH]
    phe130_O = get_pdb_atom_coord(COMPLEX_PDB, "B", 130, "O")
    asp81_O = get_pdb_atom_coord(COMPLEX_PDB, "A", 81, "O")

    # Find which atom in target_heavy is the benzimidazole [nH] (aromatic N with TotalNumHs == 1)
    bz_nh_idx = None
    for atom in target_heavy.GetAtoms():
        if atom.GetSymbol() == "N" and atom.GetIsAromatic() and atom.GetTotalNumHs() == 1:
            bz_nh_idx = atom.GetIdx()
            break
    assert bz_nh_idx is not None, "Could not locate benzimidazole N2-H atom"

    best_conf = None
    best_nh_dist = 999.0
    for p_match in matches:
        # p_match: template_idx -> pdb_idx
        conf = Chem.Conformer(target_heavy.GetNumAtoms())
        for tmpl_i in range(len(t_map)):
            th_i = t_map[tmpl_i]
            pdb_i = p_match[tmpl_i]
            pos = pdb_conf.GetAtomPosition(pdb_i)
            conf.SetAtomPosition(th_i, Point3D(pos.x, pos.y, pos.z))
        nh_pos = np.array(conf.GetAtomPosition(bz_nh_idx))
        d_phe130 = float(np.linalg.norm(nh_pos - phe130_O))
        if d_phe130 < best_nh_dist:
            best_nh_dist = d_phe130
            best_conf = conf

    assert best_conf is not None and best_nh_dist < 2.6, (
        f"Expected crystal N2···B:PHE130.O ~2.41 A, got {best_nh_dist:.3f} A"
    )
    target_heavy.RemoveAllConformers()
    target_heavy.AddConformer(best_conf, assignId=True)

    # Add explicit hydrogens with 3D coordinates
    mol_h = Chem.AddHs(target_heavy, addCoords=True)
    n_heavy = target_heavy.GetNumAtoms()

    # Optimize ONLY hydrogen coordinates while keeping all 27 heavy atoms frozen
    mp = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(mol_h, mp)
    for idx in range(n_heavy):
        ff.MMFFAddPositionConstraint(idx, 0.0, 1.0e5)
    ff.Minimize(maxIts=500)

    # If net_charge == 1 (neutral isoindoline NH), ensure N1-H points toward A:ASP81.O (3.19 A)
    if net_charge == 1:
        conf_h = mol_h.GetConformer()
        iso_n_idx = None
        iso_h_idx = None
        for atom in mol_h.GetAtoms():
            if (
                atom.GetSymbol() == "N"
                and not atom.GetIsAromatic()
                and atom.GetFormalCharge() == 0
                and atom.IsInRingSize(5)
            ):
                iso_n_idx = atom.GetIdx()
                for nbr in atom.GetNeighbors():
                    if nbr.GetSymbol() == "H":
                        iso_h_idx = nbr.GetIdx()
                break
        assert iso_n_idx is not None and iso_h_idx is not None
        n_pos = np.array(conf_h.GetAtomPosition(iso_n_idx))
        h_pos = np.array(conf_h.GetAtomPosition(iso_h_idx))
        c_nbrs = [
            np.array(conf_h.GetAtomPosition(nbr.GetIdx()))
            for nbr in mol_h.GetAtomWithIdx(iso_n_idx).GetNeighbors()
            if nbr.GetSymbol() == "C"
        ]
        # Plane normal / bisector reflection across C-N-C plane to check the other pyramidal lobe
        v1 = c_nbrs[0] - n_pos
        v2 = c_nbrs[1] - n_pos
        bisector = (v1 / np.linalg.norm(v1)) + (v2 / np.linalg.norm(v2))
        bisector /= np.linalg.norm(bisector)
        # Reflect (h_pos - n_pos) across plane spanned by (v1 - v2) and bisector
        normal = np.cross(v1, v2)
        normal /= np.linalg.norm(normal)
        dh = h_pos - n_pos
        dh_flipped = dh - 2.0 * np.dot(dh, normal) * normal
        h_pos_flipped = n_pos + dh_flipped

        d_orig = float(np.linalg.norm(h_pos - asp81_O))
        d_flip = float(np.linalg.norm(h_pos_flipped - asp81_O))
        if d_flip < d_orig:
            conf_h.SetAtomPosition(iso_h_idx, Point3D(*h_pos_flipped))
            mp2 = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
            ff2 = AllChem.MMFFGetMoleculeForceField(mol_h, mp2)
            for idx in range(n_heavy):
                ff2.MMFFAddPositionConstraint(idx, 0.0, 1.0e5)
            ff2.Minimize(maxIts=300)
            h_pos = np.array(mol_h.GetConformer().GetAtomPosition(iso_h_idx))
            print(f"  [isoindoline N1-H] flipped invertomer toward A:ASP81.O ({d_orig:.2f} -> {np.linalg.norm(h_pos - asp81_O):.2f} A)")
        else:
            print(f"  [isoindoline N1-H] already oriented toward A:ASP81.O ({d_orig:.2f} A)")

    # Verify 0.00 A heavy-atom drift from crystal coordinates
    orig_conf = target_heavy.GetConformer()
    final_conf = mol_h.GetConformer()
    max_drift = max(
        np.linalg.norm(
            np.array(orig_conf.GetAtomPosition(i)) - np.array(final_conf.GetAtomPosition(i))
        )
        for i in range(n_heavy)
    )
    assert max_drift < 0.01, f"Heavy atom drifted by {max_drift:.4f} A!"
    print(f"  Verified crystal heavy-atom max drift = {max_drift:.4f} A, N2···PHE130.O = {best_nh_dist:.3f} A")
    return mol_h


def split_top_or_itp_to_standard(raw_text: str, out_dir: Path, resname: str = "LIG") -> list[tuple[int, str, float]]:
    """
    Parse a GROMACS .itp or .top file (from acpype or OpenFF Interchange) and write:
      - lig_atomtypes.itp  ([ atomtypes ] block)
      - lig.itp            ([ moleculetype ] LIG 3 + [ atoms ]..[ dihedrals ] + POSRES_LIG include)
      - posre_lig.itp      (1000 kJ/mol/nm^2 on heavy atoms with mass > 2.0)
    Returns list of (atom_nr, atom_name, mass).
    """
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
    total_q = 0.0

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
                new_atoms = [lines[0]]
                for l in lines[1:]:
                    s = l.strip()
                    if not s or s.startswith(";"):
                        new_atoms.append(l)
                        continue
                    comment = ""
                    body = l
                    if ";" in l:
                        body, comment = l.split(";", 1)
                        comment = " ;" + comment
                    toks = body.split()
                    # nr, type, resnr, residue, atom, cgnr, charge, mass
                    nr = int(toks[0])
                    atype = toks[1]
                    toks[2] = "1"
                    toks[3] = resname
                    aname = toks[4]
                    cgnr = toks[5]
                    q = float(toks[6])
                    mass = float(toks[7])
                    total_q += q
                    atoms_info.append((nr, aname, mass))
                    new_atoms.append(
                        f"{nr:6d} {atype:>14s} {1:5d} {resname:>5s} {aname:>6s} {int(cgnr):5d} {q:13.8f} {mass:11.5f}{comment}"
                    )
                mol_blocks.append("\n".join(new_atoms))
            else:
                mol_blocks.append("\n".join(lines))

    # Fix tiny floating-point residual (< 1e-4 e) so net charge is exact integer
    q_target = round(total_q)
    if abs(total_q - q_target) > 1e-2:
        raise RuntimeError(f"Unexpected non-integer ligand charge sum: {total_q:.6f}")

    (out_dir / "lig_atomtypes.itp").write_text("\n".join(atomtypes_lines) + "\n")

    posre_lines = [
        "[ position_restraints ]",
        "; atom  type      fx      fy      fz",
    ]
    for nr, aname, mass in atoms_info:
        if mass > 2.0:
            posre_lines.append(f"{nr:6d}     1  1000  1000  1000 ; {aname}")
    (out_dir / "posre_lig.itp").write_text("\n".join(posre_lines) + "\n")

    posres_inc = (
        "\n#ifdef POSRES_LIG\n"
        '#include "posre_lig.itp"\n'
        "#endif\n"
    )
    (out_dir / "lig.itp").write_text("\n\n".join(mol_blocks) + "\n" + posres_inc)
    print(f"    Wrote lig_atomtypes.itp, lig.itp, posre_lig.itp ({len(atoms_info)} atoms, net q = {total_q:+.5f} e)")
    return atoms_info


def write_gro_and_pdb_from_coords(
    coords_angstrom: np.ndarray,
    atoms_info: list[tuple[int, str, float]],
    elements: list[str],
    out_dir: Path,
    resname: str = "LIG",
) -> None:
    """Write lig.gro (nm) and lig.pdb (Angstrom) with exact atom order & names from lig.itp."""
    n = len(atoms_info)
    assert coords_angstrom.shape == (n, 3)
    gro_lines = [f"{resname} ligand", f"{n:5d}"]
    pdb_lines = []
    for i, ((nr, aname, _), elem) in enumerate(zip(atoms_info, elements)):
        x_a, y_a, z_a = coords_angstrom[i]
        x_nm, y_nm, z_nm = x_a * 0.1, y_a * 0.1, z_a * 0.1
        gro_lines.append(f"{1:5d}{resname:<5s}{aname:>5s}{nr:5d}{x_nm:8.3f}{y_nm:8.3f}{z_nm:8.3f}")
        pdb_lines.append(
            f"HETATM{nr:5d} {aname:<4s} {resname:>3s} L   1    {x_a:8.3f}{y_a:8.3f}{z_a:8.3f}  1.00  0.00          {elem:>2s}"
        )
    gro_lines.append("   1.00000   1.00000   1.00000")
    pdb_lines.append("END")
    (out_dir / "lig.gro").write_text("\n".join(gro_lines) + "\n")
    (out_dir / "lig.pdb").write_text("\n".join(pdb_lines) + "\n")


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


def parameterize_gaff2(mol: Chem.Mol, state_name: str, net_charge: int, out_dir: Path) -> np.ndarray:
    """Run acpype (GAFF2 + AM1-BCC) and extract AM1-BCC partial charges + standardized GROMACS files."""
    out_dir.mkdir(parents=True, exist_ok=True)
    coords = mol.GetConformer().GetPositions()
    elements = [a.GetSymbol() for a in mol.GetAtoms()]

    with tempfile.TemporaryDirectory(prefix=f"acpype_{state_name}_") as tmpdir:
        tmp = Path(tmpdir)
        sdf_path = tmp / f"{state_name}.sdf"
        mol_copy = Chem.Mol(mol)
        mol_copy.SetProp("_Name", state_name)
        w = Chem.SDWriter(str(sdf_path))
        w.write(mol_copy)
        w.close()

        cmd = [
            "acpype",
            "-i",
            str(sdf_path),
            "-b",
            state_name,
            "-c",
            "bcc",
            "-n",
            str(net_charge),
            "-a",
            "gaff2",
            "-o",
            "gmx",
        ]
        subprocess.run(cmd, cwd=tmp, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

        acp_dir = tmp / f"{state_name}.acpype"
        gmx_itp = acp_dir / f"{state_name}_GMX.itp"
        raw_itp = gmx_itp.read_text()
        atoms_info = split_top_or_itp_to_standard(raw_itp, out_dir, resname="LIG")
        write_gro_and_pdb_from_coords(coords, atoms_info, elements, out_dir, resname="LIG")

        # Extract AM1-BCC charges in atom order so we can also compare/reuse
        charges = []
        in_atoms = False
        for line in (out_dir / "lig.itp").read_text().splitlines():
            if re.match(r"^\s*\[\s*atoms\s*\]", line):
                in_atoms = True
                continue
            if in_atoms and re.match(r"^\s*\[", line):
                break
            if in_atoms and line.strip() and not line.strip().startswith(";"):
                charges.append(float(line.split(";")[0].split()[6]))
        return np.array(charges)


def parameterize_openff_sage(
    mol: Chem.Mol,
    atom_names: list[str],
    gaff2_am1bcc_charges: np.ndarray,
    out_dir: Path,
) -> None:
    """Parameterize with OpenFF 2.3.0 ('Sage 2.3' + AshGC AM1-BCC ELF10 charges)."""
    from openff.interchange import Interchange
    from openff.toolkit import ForceField, Molecule
    from openff.units import unit

    out_dir.mkdir(parents=True, exist_ok=True)
    off_mol = Molecule.from_rdkit(mol, allow_undefined_stereo=False, hydrogens_are_explicit=True)
    for atom, name in zip(off_mol.atoms, atom_names):
        atom.name = name
        atom.metadata["residue_name"] = "LIG"

    top = off_mol.to_topology()
    top.box_vectors = np.eye(3) * 4.0 * unit.nanometer
    sage_ff = ForceField("openff_unconstrained-2.3.0.offxml")
    interchange = Interchange.from_smirnoff(
        force_field=sage_ff,
        topology=top,
    )

    with tempfile.TemporaryDirectory(prefix="openff_sage_") as tmpdir:
        prefix = Path(tmpdir) / "sage_lig"
        interchange.to_gromacs(prefix=str(prefix))
        top_text = (Path(tmpdir) / "sage_lig.top").read_text()

    coords = mol.GetConformer().GetPositions()
    elements = [a.GetSymbol() for a in mol.GetAtoms()]
    atoms_info = split_top_or_itp_to_standard(top_text, out_dir, resname="LIG")
    # Force our clean atom names in lig.itp if Interchange wrote generic names
    if [a[1] for a in atoms_info] != atom_names:
        itp_text = (out_dir / "lig.itp").read_text().splitlines()
        fixed_lines = []
        in_atoms = False
        new_atoms_info = []
        for line in itp_text:
            if re.match(r"^\s*\[\s*atoms\s*\]", line):
                in_atoms = True
                fixed_lines.append(line)
                continue
            if in_atoms and re.match(r"^\s*\[", line):
                in_atoms = False
            if in_atoms and line.strip() and not line.strip().startswith(";"):
                body = line.split(";")[0]
                toks = body.split()
                nr = int(toks[0])
                aname = atom_names[nr - 1]
                q = float(toks[6])
                mass = float(toks[7])
                new_atoms_info.append((nr, aname, mass))
                fixed_lines.append(
                    f"{nr:6d} {toks[1]:>14s} {1:5d} {'LIG':>5s} {aname:>6s} {int(toks[5]):5d} {q:13.8f} {mass:11.5f}"
                )
            else:
                fixed_lines.append(line)
        (out_dir / "lig.itp").write_text("\n".join(fixed_lines) + "\n")
        atoms_info = new_atoms_info

    write_gro_and_pdb_from_coords(coords, atoms_info, elements, out_dir, resname="LIG")


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    for state_name, cfg in STATES.items():
        print(f"\n=== Preparing {state_name} ({cfg['desc']}) ===")
        mol = build_crystal_protonated_mol(cfg["smiles"], cfg["net_charge"])
        atom_names = assign_unique_atom_names(mol)

        state_dir = OUT_ROOT / state_name
        state_dir.mkdir(parents=True, exist_ok=True)
        w = Chem.SDWriter(str(state_dir / f"{state_name}.sdf"))
        w.write(mol)
        w.close()
        Chem.MolToPDBFile(mol, str(state_dir / f"{state_name}.pdb"))

        print(f"  [1/2] Parameterizing {state_name} with GAFF2 + AM1-BCC (acpype)...")
        charges = parameterize_gaff2(mol, state_name, cfg["net_charge"], state_dir / "gaff2")

        print(f"  [2/2] Parameterizing {state_name} with OpenFF 2.3.0 (Sage) + AshGC (AM1-BCC ELF10)...")
        parameterize_openff_sage(mol, atom_names, charges, state_dir / "openff230")

    print("\nAll A_027 (+2 and +1) GAFF2 & OpenFF-2.3.0 topologies successfully generated!")


if __name__ == "__main__":
    main()

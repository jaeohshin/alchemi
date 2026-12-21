"""Prepare Dengue-2 NS2B-NS3 reference receptor PDB for GROMACS (Amber99SB-ILDN).

Operations performed:
1. Separate LIG (A_027) with its CONECT records -> data/prepared/ref_lig_A027.pdb
2. Separate distant surface ZN (C:101, 26.26 A from LIG) -> data/prepared/ref_zn_removed.pdb
3. Strip ANISOU records and resolve AltLoc on B:VAL57 (keep conformer 'A', occ=1.00)
4. Assign verified histidine protonation states at assay pH 8.5:
   - B:HIS47 -> HID (ND1->VAL40.O 3.21A, NE2<-LYS84.N 2.96A)
   - B:HIS51 -> HID (catalytic triad: ND1->ASP75.OD2 2.48A, NE2<-SER135.OG 2.97A)
   - B:HIS60 -> HID (ND1->LEU53.O 3.20A)
5. Split Chain B at missing loop 28-32 (GLN27-TYR33) into Chain B (17-27) and Chain C (33-172)
6. Add clash-free neutral ACE (N-term) and NME (C-term) caps to all 3 segments
   -> data/prepared/receptor_clean_capped.pdb
"""

from __future__ import annotations

import math
from pathlib import Path
import numpy as np

RAW_PDB = Path("data/raw/alchemistry-2027-challenge_reference_complex.pdb")
PREP_DIR = Path("data/prepared")
PREP_DIR.mkdir(parents=True, exist_ok=True)

OUT_RECEPTOR = PREP_DIR / "receptor_clean_capped.pdb"
OUT_LIG = PREP_DIR / "ref_lig_A027.pdb"
OUT_ZN = PREP_DIR / "ref_zn_removed.pdb"

HIS_STATES = {
    ("B", 47): "HID",
    ("B", 51): "HID",
    ("B", 60): "HID",
}


def unit(v: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(v)
    if n < 1e-8:
        raise ValueError("Zero-length vector")
    return v / n


def rotate_around_axis(vec: np.ndarray, axis: np.ndarray, angle_rad: float) -> np.ndarray:
    k = unit(axis)
    c = math.cos(angle_rad)
    s = math.sin(angle_rad)
    return vec * c + np.cross(k, vec) * s + k * np.dot(k, vec) * (1.0 - c)


def place_nme_atoms(
    ca: np.ndarray,
    c: np.ndarray,
    o: np.ndarray,
    all_coords: np.ndarray,
    exclude_coords: np.ndarray,
) -> dict[str, np.ndarray]:
    """Place NME (N, CH3) bonded to C-terminal C with standard trans-peptide geometry."""
    # Peptide N lies in CA-C-O plane, bisecting exterior of CA-C and O-C
    v_ca = unit(ca - c)
    v_o = unit(o - c)
    # Normal to peptide plane
    normal = unit(np.cross(v_ca, v_o))
    # Direction from C to N: 116 deg from C->CA, opposite to O
    # Rotate v_ca by 116 deg around normal (pick sign away from v_o)
    cand1 = rotate_around_axis(v_ca, normal, math.radians(116.2))
    cand2 = rotate_around_axis(v_ca, normal, math.radians(-116.2))
    d_n = cand1 if np.dot(cand1, v_o) < np.dot(cand2, v_o) else cand2
    pos_n = c + 1.33 * d_n

    # Place CH3 at 121.7 deg from N->C, trans (180 deg) to C->O in plane,
    # checking small omega perturbations only if needed for clash avoidance
    v_nc = unit(c - pos_n)
    # Base trans direction: away from O (same side as CA)
    cand_m1 = rotate_around_axis(v_nc, normal, math.radians(121.7))
    cand_m2 = rotate_around_axis(v_nc, normal, math.radians(-121.7))
    d_ch3_trans = cand_m1 if np.dot(cand_m1, v_o) < np.dot(cand_m2, v_o) else cand_m2

    # Check clearance (exclude C, CA, O of terminal residue)
    mask = np.ones(len(all_coords), dtype=bool)
    for ex in exclude_coords:
        mask &= np.linalg.norm(all_coords - ex, axis=1) > 0.1
    check_coords = all_coords[mask]

    best_ch3 = pos_n + 1.46 * d_ch3_trans
    best_score = -1.0
    for deg in [0, 10, -10, 20, -20, 30, -30, 180]:
        d_try = rotate_around_axis(d_ch3_trans, v_nc, math.radians(deg))
        p_try = pos_n + 1.46 * d_try
        min_d = float(np.min(np.linalg.norm(check_coords - p_try, axis=1)))
        # Prefer near-trans (deg=0) if clash-free (>= 2.8 A)
        if deg == 0 and min_d >= 2.8:
            best_ch3 = p_try
            best_score = min_d
            break
        if min_d > best_score:
            best_score = min_d
            best_ch3 = p_try

    return {"N": pos_n, "CH3": best_ch3}


def place_ace_atoms(
    n: np.ndarray,
    ca: np.ndarray,
    c_res: np.ndarray,
    all_coords: np.ndarray,
    exclude_coords: np.ndarray,
) -> dict[str, np.ndarray]:
    """Place ACE (CH3, C, O) bonded to N-terminal N with clash-free phi torsion."""
    v_nca = unit(ca - n)
    v_cac = unit(c_res - ca)
    # Orthogonal vector to v_nca in N-CA-C plane
    perp = v_cac - np.dot(v_cac, v_nca) * v_nca
    if np.linalg.norm(perp) < 1e-4:
        perp = np.array([1.0, 0.0, 0.0])
        perp = perp - np.dot(perp, v_nca) * v_nca
    perp = unit(perp)

    mask = np.ones(len(all_coords), dtype=bool)
    for ex in exclude_coords:
        mask &= np.linalg.norm(all_coords - ex, axis=1) > 0.1
    check_coords = all_coords[mask]

    best_atoms = None
    best_min_dist = -1.0

    # Sample phi rotation around N-CA axis to place ACE cleanly into solvent
    for phi_deg in range(0, 360, 15):
        rad_dir = rotate_around_axis(perp, v_nca, math.radians(phi_deg))
        # C at 121.7 deg from N->CA, distance 1.33 A
        # cos(121.7) along v_nca, sin(121.7) along rad_dir
        d_c = math.cos(math.radians(121.7)) * v_nca + math.sin(math.radians(121.7)) * rad_dir
        pos_c = n + 1.33 * unit(d_c)

        # Plane of peptide bond: defined by C->N and N->CA
        v_cn = unit(n - pos_c)
        normal = unit(np.cross(v_cn, v_nca))
        # O at 123 deg from C->N, cis to N->CA (standard trans-peptide: O cis to CA, CH3 trans to CA)
        o1 = rotate_around_axis(v_cn, normal, math.radians(123.0))
        o2 = rotate_around_axis(v_cn, normal, math.radians(-123.0))
        d_o = o1 if np.dot(o1, v_nca) > np.dot(o2, v_nca) else o2
        pos_o = pos_c + 1.23 * unit(d_o)

        # CH3 at 116.2 deg from C->N, trans to CA (opposite side of O)
        m1 = rotate_around_axis(v_cn, normal, math.radians(116.2))
        m2 = rotate_around_axis(v_cn, normal, math.radians(-116.2))
        d_ch3 = m1 if np.dot(m1, d_o) < np.dot(m2, d_o) else m2
        pos_ch3 = pos_c + 1.52 * unit(d_ch3)

        # Evaluate minimum nonbonded distance of C, O, CH3 to existing atoms
        d_c_min = float(np.min(np.linalg.norm(check_coords - pos_c, axis=1)))
        d_o_min = float(np.min(np.linalg.norm(check_coords - pos_o, axis=1)))
        d_m_min = float(np.min(np.linalg.norm(check_coords - pos_ch3, axis=1)))
        score = min(d_c_min, d_o_min, d_m_min)
        if score > best_min_dist:
            best_min_dist = score
            best_atoms = {"CH3": pos_ch3, "C": pos_c, "O": pos_o}

    assert best_atoms is not None
    return best_atoms


def fmt_atom_line(
    serial: int,
    atom_name: str,
    resname: str,
    chain: str,
    resseq: int,
    xyz: np.ndarray,
    element: str,
    bfac: float = 50.0,
) -> str:
    aname = f" {atom_name:<3s}" if len(atom_name) < 4 else f"{atom_name:<4s}"
    return (
        f"ATOM  {serial:5d} {aname} {resname:>3s} {chain:1s}{resseq:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00{bfac:6.2f}          {element:>2s}  "
    )


def main() -> None:
    lines = RAW_PDB.read_text().splitlines()

    cryst1 = [l for l in lines if l.startswith("CRYST1")]
    lig_lines = []
    zn_lines = []
    conect_lines = [l for l in lines if l.startswith("CONECT")]

    # Collect cleaned protein atoms grouped by new chain segment
    # Chain A: original A (50-87)
    # Chain B: original B (17-27)
    # Chain C: original B (33-172)
    segments: dict[str, list[dict]] = {"A": [], "B": [], "C": []}
    skipped_altloc_b = 0

    for line in lines:
        rec = line[:6].strip()
        if rec == "HETATM":
            resname = line[17:20].strip()
            if resname == "LIG":
                lig_lines.append(line)
            elif resname == "ZN":
                zn_lines.append(line)
        elif rec == "ATOM":
            alt = line[16].strip()
            if alt not in ("", "A"):
                skipped_altloc_b += 1
                continue
            aname = line[12:16].strip()
            resname = line[17:20].strip()
            orig_chain = line[21].strip()
            resseq = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfac = float(line[60:66])
            elem = line[76:78].strip()

            # Rename histidines
            if (orig_chain, resseq) in HIS_STATES:
                resname = HIS_STATES[(orig_chain, resseq)]

            if orig_chain == "A":
                seg = "A"
            elif orig_chain == "B" and resseq <= 27:
                seg = "B"
            elif orig_chain == "B" and resseq >= 33:
                seg = "C"
            else:
                raise ValueError(f"Unexpected residue {orig_chain}:{resseq}")

            segments[seg].append(
                {
                    "aname": aname,
                    "resname": resname,
                    "chain": seg,
                    "resseq": resseq,
                    "xyz": np.array([x, y, z], dtype=float),
                    "bfac": bfac,
                    "elem": elem,
                }
            )

    # Save LIG and ZN separately
    OUT_LIG.write_text("\n".join(lig_lines + conect_lines + ["END"]) + "\n")
    OUT_ZN.write_text("\n".join(zn_lines + ["END"]) + "\n")

    # Build coordinate cloud of all protein atoms (incrementally updated as caps are added)
    all_coords_list = [a["xyz"] for seg in ("A", "B", "C") for a in segments[seg]]

    def get_res_atoms(seg: str, resseq: int) -> dict[str, np.ndarray]:
        return {a["aname"]: a["xyz"] for a in segments[seg] if a["resseq"] == resseq}

    # Add ACE and NME caps to each segment
    cap_report = []
    capped_segments: dict[str, list[dict]] = {}

    for seg in ("A", "B", "C"):
        atoms = segments[seg]
        resseqs = sorted({a["resseq"] for a in atoms})
        first_r, last_r = resseqs[0], resseqs[-1]

        # N-terminal ACE
        first_map = get_res_atoms(seg, first_r)
        all_coords_arr = np.array(all_coords_list)
        ace_xyz = place_ace_atoms(
            n=first_map["N"],
            ca=first_map["CA"],
            c_res=first_map["C"],
            all_coords=all_coords_arr,
            exclude_coords=np.array([first_map["N"], first_map["CA"]]),
        )
        ace_atoms = [
            {"aname": "CH3", "resname": "ACE", "chain": seg, "resseq": first_r - 1, "xyz": ace_xyz["CH3"], "bfac": 50.0, "elem": "C"},
            {"aname": "C", "resname": "ACE", "chain": seg, "resseq": first_r - 1, "xyz": ace_xyz["C"], "bfac": 50.0, "elem": "C"},
            {"aname": "O", "resname": "ACE", "chain": seg, "resseq": first_r - 1, "xyz": ace_xyz["O"], "bfac": 50.0, "elem": "O"},
        ]
        # Compute min nonbonded distance (excluding first_r N and CA)
        mask = np.ones(len(all_coords_arr), dtype=bool)
        for ex in (first_map["N"], first_map["CA"]):
            mask &= np.linalg.norm(all_coords_arr - ex, axis=1) > 0.1
        min_ace = min(float(np.min(np.linalg.norm(all_coords_arr[mask] - a["xyz"], axis=1))) for a in ace_atoms)
        for a in ace_atoms:
            all_coords_list.append(a["xyz"])
        cap_report.append(f"Chain {seg} N-cap ACE {first_r - 1} (before {first_r}): min nonbonded dist = {min_ace:.2f} A")

        # C-terminal NME
        last_map = get_res_atoms(seg, last_r)
        all_coords_arr = np.array(all_coords_list)
        nme_xyz = place_nme_atoms(
            ca=last_map["CA"],
            c=last_map["C"],
            o=last_map["O"],
            all_coords=all_coords_arr,
            exclude_coords=np.array([last_map["CA"], last_map["C"], last_map["O"]]),
        )
        nme_atoms = [
            {"aname": "N", "resname": "NME", "chain": seg, "resseq": last_r + 1, "xyz": nme_xyz["N"], "bfac": 50.0, "elem": "N"},
            {"aname": "CH3", "resname": "NME", "chain": seg, "resseq": last_r + 1, "xyz": nme_xyz["CH3"], "bfac": 50.0, "elem": "C"},
        ]
        mask = np.ones(len(all_coords_arr), dtype=bool)
        for ex in (last_map["CA"], last_map["C"], last_map["O"]):
            mask &= np.linalg.norm(all_coords_arr - ex, axis=1) > 0.1
        min_nme = min(float(np.min(np.linalg.norm(all_coords_arr[mask] - a["xyz"], axis=1))) for a in nme_atoms)
        for a in nme_atoms:
            all_coords_list.append(a["xyz"])
        cap_report.append(f"Chain {seg} C-cap NME {last_r + 1} (after {last_r}): min nonbonded dist = {min_nme:.2f} A")

        capped_segments[seg] = ace_atoms + atoms + nme_atoms

    # Write final cleaned receptor PDB
    out_lines = []
    if cryst1:
        out_lines.append(cryst1[0])
    serial = 1
    for seg in ("A", "B", "C"):
        for a in capped_segments[seg]:
            out_lines.append(
                fmt_atom_line(
                    serial=serial,
                    atom_name=a["aname"],
                    resname=a["resname"],
                    chain=a["chain"],
                    resseq=a["resseq"],
                    xyz=a["xyz"],
                    element=a["elem"],
                    bfac=a["bfac"],
                )
            )
            serial += 1
        out_lines.append("TER")
    out_lines.append("END")
    OUT_RECEPTOR.write_text("\n".join(out_lines) + "\n")

    print(f"Wrote cleaned capped receptor : {OUT_RECEPTOR} ({serial - 1} heavy atoms)")
    print(f"Wrote reference ligand (A_027): {OUT_LIG} ({len(lig_lines)} heavy atoms)")
    print(f"Wrote removed surface ZN      : {OUT_ZN} ({len(zn_lines)} atom)")
    print(f"Skipped altLoc!=A atoms       : {skipped_altloc_b}")
    print("\nTerminal caps placement & clearance:")
    for line in cap_report:
        print("  -", line)


if __name__ == "__main__":
    main()


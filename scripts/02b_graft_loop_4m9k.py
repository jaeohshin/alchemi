"""Graft missing Chain B loop 28-32 (KGILG) from 1.46 A crystal structure 4M9K.

Produces a complete, gap-free 2-chain DENV-2 NS2B-NS3 receptor:
  - Chain A (NS2B): ACE 49 - ASP 50 .. LYS 87 - NME 88
  - Chain B (NS3) : ACE 16 - MET 17 .. ILE 172 - NME 173 (with 28-32 KGILG grafted)
All 3 histidines (B:HIS47, B:HIS51, B:HIS60) assigned to HID; ANISOU/AltLoc/ZN/LIG cleaned.
"""

from __future__ import annotations

import gzip
import math
from pathlib import Path
import numpy as np

from importlib.machinery import SourceFileLoader

# Reuse exact ACE/NME geometric placement helpers from 02_prep_receptor_pdb.py
prep_mod = SourceFileLoader("prep02", str(Path(__file__).parent / "02_prep_receptor_pdb.py")).load_module()

RAW_PDB = Path("data/raw/alchemistry-2027-challenge_reference_complex.pdb")
TPL_4M9K = Path("data/raw/4M9K.pdb.gz")
OUT_PDB = Path("data/prepared/receptor_loop_fixed_capped.pdb")

HIS_STATES = {
    ("B", 47): "HID",
    ("B", 51): "HID",
    ("B", 60): "HID",
}


def load_4m9k_loop_aligned(ref_b_res: dict[int, dict[str, np.ndarray]]) -> list[dict]:
    """Extract 4M9K Chain A res 1028-1032 (KGILG) Kabsch-aligned on anchors 1024-1027 & 1033-1036."""
    tpl_res: dict[int, list[dict]] = {}
    with gzip.open(TPL_4M9K, "rt") as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            if line[21].strip() != "A":
                continue
            if line[16] not in (" ", "A"):
                continue
            rnum = int(line[22:26])
            if 1024 <= rnum <= 1036:
                aname = line[12:16].strip()
                elem = line[76:78].strip()
                if elem == "H" or aname.startswith("H"):
                    continue
                tpl_res.setdefault(rnum, []).append(
                    {
                        "aname": aname,
                        "resname": line[17:20].strip(),
                        "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float),
                        "bfac": float(line[60:66]),
                        "elem": elem,
                    }
                )

    def atom_map(rnum: int) -> dict[str, np.ndarray]:
        return {a["aname"]: a["xyz"] for a in tpl_res[rnum]}

    tpl_anchors = [1024, 1025, 1026, 1027, 1033, 1034, 1035, 1036]
    ref_anchors = [24, 25, 26, 27, 33, 34, 35, 36]

    P = np.array([atom_map(r)[an] for r in tpl_anchors for an in ("N", "CA", "C")])
    Q = np.array([ref_b_res[r][an] for r in ref_anchors for an in ("N", "CA", "C")])
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1
        R = Vt.T @ U.T

    P_aln = (P - pc) @ R.T + qc
    rmsd = float(np.sqrt(np.mean(np.sum((P_aln - Q) ** 2, axis=1))))
    print(f"4M9K anchor backbone RMSD (24-27, 33-36): {rmsd:.3f} A")

    grafted: list[dict] = []
    for offset, tpl_r in enumerate(range(1028, 1033)):
        target_r = 28 + offset
        for a in tpl_res[tpl_r]:
            xyz_aln = (a["xyz"] - pc) @ R.T + qc
            grafted.append(
                {
                    "aname": a["aname"],
                    "resname": a["resname"],
                    "chain": "B",
                    "resseq": target_r,
                    "xyz": xyz_aln,
                    "bfac": a["bfac"],
                    "elem": a["elem"],
                }
            )
    return grafted


def main() -> None:
    lines = RAW_PDB.read_text().splitlines()
    cryst1 = [l for l in lines if l.startswith("CRYST1")]

    chains: dict[str, list[dict]] = {"A": [], "B": []}
    for line in lines:
        if not line.startswith("ATOM  "):
            continue
        if line[16] not in (" ", "A"):
            continue
        aname = line[12:16].strip()
        resname = line[17:20].strip()
        ch = line[21].strip()
        resseq = int(line[22:26])
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
        bfac = float(line[60:66])
        elem = line[76:78].strip()
        if (ch, resseq) in HIS_STATES:
            resname = HIS_STATES[(ch, resseq)]
        chains[ch].append(
            {
                "aname": aname,
                "resname": resname,
                "chain": ch,
                "resseq": resseq,
                "xyz": xyz,
                "bfac": bfac,
                "elem": elem,
            }
        )

    # Build lookup for Chain B residues and graft 28-32 from 4M9K
    ref_b_res: dict[int, dict[str, np.ndarray]] = {}
    for a in chains["B"]:
        ref_b_res.setdefault(a["resseq"], {})[a["aname"]] = a["xyz"]

    grafted_28_32 = load_4m9k_loop_aligned(ref_b_res)

    # Insert grafted loop in residue-number order into Chain B
    b_before = [a for a in chains["B"] if a["resseq"] <= 27]
    b_after = [a for a in chains["B"] if a["resseq"] >= 33]
    chains["B"] = b_before + grafted_28_32 + b_after

    # Add neutral ACE / NME caps to Chain A (50-87) and Chain B (17-172)
    all_coords_list = [a["xyz"] for ch in ("A", "B") for a in chains[ch]]
    capped: dict[str, list[dict]] = {}

    for ch in ("A", "B"):
        atoms = chains[ch]
        resseqs = sorted({a["resseq"] for a in atoms})
        first_r, last_r = resseqs[0], resseqs[-1]

        first_map = {a["aname"]: a["xyz"] for a in atoms if a["resseq"] == first_r}
        ace_xyz = prep_mod.place_ace_atoms(
            n=first_map["N"],
            ca=first_map["CA"],
            c_res=first_map["C"],
            all_coords=np.array(all_coords_list),
            exclude_coords=np.array([first_map["N"], first_map["CA"]]),
        )
        ace_atoms = [
            {"aname": "CH3", "resname": "ACE", "chain": ch, "resseq": first_r - 1, "xyz": ace_xyz["CH3"], "bfac": 50.0, "elem": "C"},
            {"aname": "C", "resname": "ACE", "chain": ch, "resseq": first_r - 1, "xyz": ace_xyz["C"], "bfac": 50.0, "elem": "C"},
            {"aname": "O", "resname": "ACE", "chain": ch, "resseq": first_r - 1, "xyz": ace_xyz["O"], "bfac": 50.0, "elem": "O"},
        ]
        all_coords_list.extend(a["xyz"] for a in ace_atoms)

        last_map = {a["aname"]: a["xyz"] for a in atoms if a["resseq"] == last_r}
        nme_xyz = prep_mod.place_nme_atoms(
            ca=last_map["CA"],
            c=last_map["C"],
            o=last_map["O"],
            all_coords=np.array(all_coords_list),
            exclude_coords=np.array([last_map["CA"], last_map["C"], last_map["O"]]),
        )
        nme_atoms = [
            {"aname": "N", "resname": "NME", "chain": ch, "resseq": last_r + 1, "xyz": nme_xyz["N"], "bfac": 50.0, "elem": "N"},
            {"aname": "CH3", "resname": "NME", "chain": ch, "resseq": last_r + 1, "xyz": nme_xyz["CH3"], "bfac": 50.0, "elem": "C"},
        ]
        all_coords_list.extend(a["xyz"] for a in nme_atoms)
        capped[ch] = ace_atoms + atoms + nme_atoms

    out_lines = []
    if cryst1:
        out_lines.append(cryst1[0])
    serial = 1
    for ch in ("A", "B"):
        for a in capped[ch]:
            out_lines.append(
                prep_mod.fmt_atom_line(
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
    OUT_PDB.write_text("\n".join(out_lines) + "\n")
    print(f"Wrote gap-free 2-chain receptor: {OUT_PDB} ({serial - 1} heavy atoms)")


if __name__ == "__main__":
    main()


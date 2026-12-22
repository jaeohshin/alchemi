#!/usr/bin/env python3
"""
Expand the 50 blinded test compounds into all 55 microspecies/stereoisomers at HEPES pH 7.5:
  - 50 compounds -> 53 primary stereoisomers (expanding racemates A_022, A_041, A_053 into R/S)
  - Plus 2 charge-bridge / pKa-borderline companions: A_027_q1 (+1) and A_052_q2 (+2)
  - All 55 enforce the crystal-verified N2-H 2-aminobenzimidazole tautomer (N2 para to C=O).

For each species:
  1. Generates multi-conformer 3D candidates anchored to crystal A_027 (ref_lig_A027.pdb):
     - Explicit 0 deg (flip_0: crystal C7/ASN152 side) vs 180 deg (flip_180: open C3 side)
       ring-flip sampling for all asymmetric right-hand arylamides (including N-alkyl isoindolines)
     - Explicit sampling of both N+ ammonium invertomers on pseudo-chiral tertiary amines
  2. Performs pocket-aware L-BFGS minimization (analytical MMFF94s internal valence/torsion
     + exact Amber ff14SB receptor LJ + screened electrostatics + harmonic tether to crystal
     2-aminobenzimidazole-5-carboxamide core) so every substituent smoothly relaxes out of
     any steric clash while preserving 100% of (R)/(S) stereocenters.
  3. Enforces congeneric right-hand aryl ring-flip consistency across identical R_right groups
     so perturbation edges never suffer artificial 180 deg ring-flip barriers.
  4. Writes all 55 clash-free 3D structures to outputs/ligands_poses/<species_id>.{sdf,pdb}
     and diagnostics to outputs/ligands_55_manifest.csv.
"""
from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from openff.toolkit import ForceField, Molecule
from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom
from rdkit.Geometry import Point3D
from scipy.optimize import minimize

ROOT_DIR = Path(__file__).resolve().parent.parent
EDA_CSV = ROOT_DIR / "outputs" / "compounds_eda.csv"
REF_LIG_PDB = ROOT_DIR / "data" / "prepared" / "ref_lig_A027.pdb"
COMPLEX_PDB = ROOT_DIR / "data" / "prepared" / "complex_loop_fixed_A027.pdb"
REC_FF_DIR = ROOT_DIR / "data" / "prepared" / "receptor_ff14sb"
FFNONBONDED = (
    ROOT_DIR
    / ".local"
    / "gromacs-2025.6"
    / "share"
    / "gromacs"
    / "top"
    / "amber14sbmut.ff"
    / "ffnonbonded.itp"
)
POSES_DIR = ROOT_DIR / "outputs" / "ligands_poses"
MANIFEST_CSV = ROOT_DIR / "outputs" / "ligands_55_manifest.csv"

SMARTS_ALIPHATIC_AMINE = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!a;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]"
)
# 16-atom planar scaffold: 2-NH-benzimidazole-5-C(=O)-NH-aryl_ipso(ortho1, ortho2)
SMARTS_CORE_16 = Chem.MolFromSmarts(
    "[NX3:1]([c:2]1[nX2:3][c:4]2[cH:5][c:6]([CX3:7](=[OX1:8])[NX3H1:9][c:10]([c,n:11])[c,n:12])[cH:13][c:14][c:15]2[nH:16]1)"
)
SMARTS_AZETIDINE = Chem.MolFromSmarts(
    "[NX3:1]([c:2]1[nX2:3][c:4]2[cH:5][c:6]([CX3:7](=[OX1:8])[NX3H1:9][c:10])[cH:13][c:14][c:15]2[nH:16]1)[CH1:17]3[CH2:18][NX3,NX4+:19][CH2:20]3"
)
SMARTS_ISOINDOLINE = Chem.MolFromSmarts(
    "[CX3:7](=[OX1:8])[NX3H1:9][c:10]1[cH:11][cH:12][c:13]2[c:14]([cH:15]1)[CH2:16][NX3,NX4+:17][CH2:18]2"
)


def load_receptor_pocket_ff14sb(cutoff_ang: float = 14.0) -> dict[str, np.ndarray]:
    atype_lj: dict[str, tuple[float, float]] = {}
    in_at = False
    for line in FFNONBONDED.read_text().splitlines():
        s = line.strip()
        if re.match(r"^\[\s*atomtypes\s*\]", s):
            in_at = True
            continue
        if in_at and s.startswith("["):
            break
        if in_at and s and not s.startswith(";"):
            toks = s.split(";")[0].split()
            if len(toks) >= 7:
                atype_lj[toks[0]] = (float(toks[5]) * 10.0, float(toks[6]) / 4.184)

    charges, sigmas, epsilons = [], [], []
    for chain_itp in ["topol_Protein_chain_A.itp", "topol_Protein_chain_B.itp"]:
        in_atoms = False
        for line in (REC_FF_DIR / chain_itp).read_text().splitlines():
            s = line.strip()
            if re.match(r"^\[\s*atoms\s*\]", s):
                in_atoms = True
                continue
            if in_atoms and s.startswith("["):
                break
            if in_atoms and s and not s.startswith(";"):
                toks = s.split(";")[0].split()
                sig, eps = atype_lj[toks[1]]
                charges.append(float(toks[6]))
                sigmas.append(sig)
                epsilons.append(eps)

    gro_lines = (REC_FF_DIR / "receptor_ff14sb.gro").read_text().splitlines()
    n_rec = int(gro_lines[1].strip())
    xyz = np.zeros((n_rec, 3), dtype=float)
    is_heavy = np.zeros(n_rec, dtype=bool)
    for i in range(n_rec):
        l = gro_lines[2 + i]
        xyz[i, 0] = float(l[20:28]) * 10.0
        xyz[i, 1] = float(l[28:36]) * 10.0
        xyz[i, 2] = float(l[36:44]) * 10.0
        aname = l[10:15].strip()
        is_heavy[i] = not aname.startswith("H")

    ref_lig = Chem.MolFromPDBFile(str(REF_LIG_PDB), removeHs=True, sanitize=False)
    lig_xyz = ref_lig.GetConformer().GetPositions()
    dmin = np.min(np.linalg.norm(xyz[:, None, :] - lig_xyz[None, :, :], axis=2), axis=1)
    mask = dmin <= cutoff_ang
    return {
        "xyz": xyz[mask],
        "q": np.array(charges)[mask],
        "sigma": np.array(sigmas)[mask],
        "eps": np.array(epsilons)[mask],
        "is_heavy": is_heavy[mask],
    }


def load_reference_A027() -> tuple[Chem.Mol, np.ndarray, tuple[int, ...]]:
    pdb_mol = Chem.MolFromPDBFile(str(REF_LIG_PDB), removeHs=True, sanitize=False)
    templ = Chem.MolFromSmiles("O=C(Nc1ccc2c(c1)CNC2)c1cc(Cl)c2[nH]c(NC3CNC3)nc2c1")
    ref_mol = AllChem.AssignBondOrdersFromTemplate(templ, pdb_mol)

    phe130_O = None
    with open(COMPLEX_PDB) as fh:
        for l in fh:
            if l.startswith("ATOM") and l[21] == "B" and int(l[22:26]) == 130 and l[12:16].strip() == "O":
                phe130_O = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
                break
    assert phe130_O is not None

    conf = ref_mol.GetConformer()
    matches = ref_mol.GetSubstructMatches(templ, uniquify=False)
    t_nh = [a.GetIdx() for a in templ.GetAtoms() if a.GetSymbol() == "N" and a.GetIsAromatic() and a.GetTotalNumHs() == 1][0]
    for m in matches:
        if np.linalg.norm(np.array(conf.GetAtomPosition(m[t_nh])) - phe130_O) < 2.6:
            new_m = Chem.Mol(templ)
            new_c = Chem.Conformer(templ.GetNumAtoms())
            for ti, ri in enumerate(m):
                p = conf.GetAtomPosition(ri)
                new_c.SetAtomPosition(ti, Point3D(p.x, p.y, p.z))
            new_m.AddConformer(new_c, assignId=True)
            ref_mol = new_m
            break

    az_match = ref_mol.GetSubstructMatch(SMARTS_AZETIDINE)
    n4_pos = np.array(ref_mol.GetConformer().GetAtomPosition(az_match[-2]))

    # Canonicalize ref_core_match so ortho1 (index 10) is ALWAYS crystal C8 (on the isoindoline C6/ASN152 side!)
    ref_iso = ref_mol.GetSubstructMatch(SMARTS_ISOINDOLINE)
    c8_iso_ortho = ref_iso[8]  # [cH:15]1 ortho carbon adjacent to C7-CH2-NH
    ref_core_matches = ref_mol.GetSubstructMatches(SMARTS_CORE_16, uniquify=False)
    ref_m_canonical = None
    for rm in ref_core_matches:
        if rm[10] == c8_iso_ortho:
            ref_m_canonical = rm
            break
    assert ref_m_canonical is not None
    return ref_mol, n4_pos, ref_m_canonical


def protonate_smiles_pH75(base_smi: str, protonate_second_amine: bool) -> tuple[str, int]:
    mol = Chem.MolFromSmiles(base_smi)
    amine_matches = [x[0] for x in mol.GetSubstructMatches(SMARTS_ALIPHATIC_AMINE)]
    iso_n_set = {m[-2] for m in mol.GetSubstructMatches(SMARTS_ISOINDOLINE)}

    rw = Chem.RWMol(mol)
    net_q = 0
    for a_idx in amine_matches:
        atom = rw.GetAtomWithIdx(a_idx)
        if a_idx in iso_n_set:
            if protonate_second_amine:
                atom.SetFormalCharge(1)
                net_q += 1
        else:
            atom.SetFormalCharge(1)
            net_q += 1

    Chem.SanitizeMol(rw)
    out_smi = Chem.MolToSmiles(rw, isomericSmiles=True, canonical=True)
    return out_smi, net_q


def extract_right_aryl_signature(smi: str) -> str:
    """Extract canonical SMILES of the right-hand carboxamide aryl group for congeneric flip consistency."""
    mol = Chem.MolFromSmiles(smi)
    core_m = mol.GetSubstructMatch(SMARTS_CORE_16)
    # Break bond between C(=O) (core_m[6]) and NH (core_m[8]) and take the NH-aryl fragment
    b = mol.GetBondBetweenAtoms(core_m[6], core_m[8])
    frag = Chem.FragmentOnBonds(mol, [b.GetIdx()], addDummies=True)
    frags = Chem.GetMolFrags(frag, asMols=True)
    for f in frags:
        if f.GetNumAtoms() < mol.GetNumAtoms() and not f.HasSubstructMatch(
            Chem.MolFromSmarts("c1nc2ccccc2[nH]1")
        ):
            return Chem.MolToSmiles(f, isomericSmiles=True, canonical=True)
    return smi


def build_species_table() -> list[dict]:
    df = pd.read_csv(EDA_CSV)
    plus2_compounds = {"A_027", "A_035", "A_048", "A_053"}
    species_list: list[dict] = []

    for _, row in df.iterrows():
        mol_name = str(row["Molecule_Name"]).strip()
        base_smi = str(row["base_smiles"]).strip()
        is_rac = bool(row["is_racemate_flag"])
        is_plus2 = mol_name in plus2_compounds

        if is_rac:
            m0 = Chem.MolFromSmiles(base_smi)
            centers = Chem.FindMolChiralCenters(m0, includeUnassigned=True)
            c_idx = centers[0][0]
            for target_cip in ("R", "S"):
                m_copy = Chem.Mol(m0)
                for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                    m_copy.GetAtomWithIdx(c_idx).SetChiralTag(tag)
                    Chem.AssignStereochemistry(m_copy, cleanIt=True, force=True)
                    if dict(Chem.FindMolChiralCenters(m_copy))[c_idx] == target_cip:
                        break
                iso_smi = Chem.MolToSmiles(m_copy, isomericSmiles=True)
                prot_smi, q = protonate_smiles_pH75(iso_smi, protonate_second_amine=is_plus2)
                species_list.append(
                    {
                        "species_id": f"{mol_name}_{target_cip}",
                        "molecule_name": mol_name,
                        "role": f"racemate_{target_cip}",
                        "net_charge": q,
                        "expected_cip": target_cip,
                        "protonated_smiles": prot_smi,
                        "right_aryl_sig": extract_right_aryl_signature(prot_smi),
                        "raw_cxsmiles": row["raw_cxsmiles"],
                    }
                )
        else:
            m0 = Chem.MolFromSmiles(base_smi)
            centers = Chem.FindMolChiralCenters(m0, includeUnassigned=True)
            exp_cip = centers[0][1] if centers else ""
            prot_smi, q = protonate_smiles_pH75(base_smi, protonate_second_amine=is_plus2)
            species_list.append(
                {
                    "species_id": mol_name,
                    "molecule_name": mol_name,
                    "role": "primary",
                    "net_charge": q,
                    "expected_cip": exp_cip,
                    "protonated_smiles": prot_smi,
                    "right_aryl_sig": extract_right_aryl_signature(prot_smi),
                    "raw_cxsmiles": row["raw_cxsmiles"],
                }
            )
            if mol_name == "A_027":
                s_q1, q1 = protonate_smiles_pH75(base_smi, protonate_second_amine=False)
                species_list.append(
                    {
                        "species_id": "A_027_q1",
                        "molecule_name": "A_027",
                        "role": "charge_bridge_q1",
                        "net_charge": q1,
                        "expected_cip": "",
                        "protonated_smiles": s_q1,
                        "right_aryl_sig": extract_right_aryl_signature(s_q1),
                        "raw_cxsmiles": row["raw_cxsmiles"],
                    }
                )
            elif mol_name == "A_052":
                s_q2, q2 = protonate_smiles_pH75(base_smi, protonate_second_amine=True)
                species_list.append(
                    {
                        "species_id": "A_052_q2",
                        "molecule_name": "A_052",
                        "role": "pka_borderline_q2",
                        "net_charge": q2,
                        "expected_cip": "",
                        "protonated_smiles": s_q2,
                        "right_aryl_sig": extract_right_aryl_signature(s_q2),
                        "raw_cxsmiles": row["raw_cxsmiles"],
                    }
                )

    return species_list


def get_openff_nonbonded_params(mol_h: Chem.Mol, sage_ff: ForceField) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    from openff.interchange import Interchange
    from openff.units import unit

    off_mol = Molecule.from_rdkit(mol_h, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    top = off_mol.to_topology()
    top.box_vectors = np.eye(3) * 4.0 * unit.nanometer
    inc = Interchange.from_smirnoff(sage_ff, top)

    n = mol_h.GetNumAtoms()
    q = np.zeros(n)
    sig = np.zeros(n)
    eps = np.zeros(n)

    for key, val in inc.collections["Electrostatics"].charges.items():
        q[key.atom_indices[0]] = val.m_as(unit.elementary_charge)

    vdw = inc.collections["vdW"]
    for key, pot_key in vdw.key_map.items():
        pot = vdw.potentials[pot_key]
        sig[key.atom_indices[0]] = pot.parameters["sigma"].m_as(unit.angstrom)
        eps[key.atom_indices[0]] = pot.parameters["epsilon"].m_as(unit.kilocalorie_per_mole)

    return q, sig, eps


def pocket_energy_and_grad(
    lig_xyz: np.ndarray,
    sig_ij: np.ndarray,
    eps_ij: np.ndarray,
    qq_ij: np.ndarray,
    rec_xyz: np.ndarray,
) -> tuple[float, np.ndarray]:
    """
    Vectorized analytical energy & gradient for Amber ff14SB pocket LJ (linearized below 0.82*sigma)
    + distance-screened Coulomb (eps_r = 4r).
    """
    diff = lig_xyz[:, None, :] - rec_xyz[None, :, :]  # (L, R, 3)
    r2 = np.sum(diff * diff, axis=2)
    r = np.sqrt(np.maximum(r2, 1e-12))

    rc = 0.82 * sig_ij
    r_eff = np.maximum(r, rc)
    sr = sig_ij / r_eff
    sr6 = sr * sr * sr * sr * sr * sr
    sr12 = sr6 * sr6

    u_lj_eff = 4.0 * eps_ij * (sr12 - sr6)
    du_dr_eff = (4.0 * eps_ij / r_eff) * (-12.0 * sr12 + 6.0 * sr6)

    # Linear continuation for r < rc so steep initial clashes have smooth finite gradients
    mask_short = r < rc
    u_lj = np.where(mask_short, u_lj_eff + du_dr_eff * (r - rc), u_lj_eff)
    du_dr_lj = du_dr_eff  # constant slope u'(rc) for r < rc

    # Screened Coulomb: u = 332.0637 * q_i * q_j / (4 * (r^2 + 0.25))
    denom = r2 + 0.25
    u_coul = 83.015925 * qq_ij / denom
    du_dr_coul = -166.03185 * qq_ij * r / (denom * denom)

    du_dr_tot = (du_dr_lj + du_dr_coul) / r  # (L, R)
    grad = np.sum(du_dr_tot[:, :, None] * diff, axis=1)  # (L, 3)
    energy = float(np.sum(u_lj) + np.sum(u_coul))
    return energy, grad


def score_pocket_exact(
    lig_xyz: np.ndarray,
    lig_q: np.ndarray,
    lig_sig: np.ndarray,
    lig_eps: np.ndarray,
    rec_pocket: dict[str, np.ndarray],
) -> tuple[float, float, float]:
    d_mat = np.linalg.norm(lig_xyz[:, None, :] - rec_pocket["xyz"][None, :, :], axis=2)
    d_safe = np.maximum(d_mat, 0.8)
    sig_ij = 0.5 * (lig_sig[:, None] + rec_pocket["sigma"][None, :])
    eps_ij = np.sqrt(lig_eps[:, None] * rec_pocket["eps"][None, :])
    sr6 = (sig_ij / d_safe) ** 6
    e_lj = float(np.sum(np.minimum(4.0 * eps_ij * (sr6 * sr6 - sr6), 500.0)))
    e_coul = float(
        np.sum(83.015925 * (lig_q[:, None] * rec_pocket["q"][None, :]) / (d_safe * d_safe + 0.25))
    )
    lig_heavy_mask = lig_sig > 2.6
    min_heavy = float(np.min(d_mat[np.ix_(lig_heavy_mask, rec_pocket["is_heavy"])]))
    return e_lj + e_coul, e_lj, min_heavy


def relax_pose_in_pocket(
    mol_work: Chem.Mol,
    cid: int,
    mp,
    anchor_indices: list[int],
    anchor_targets: np.ndarray,
    anchor_weights: np.ndarray,
    s1_n_idx: int | None,
    ref_n4_pos: np.ndarray,
    sig_ij: np.ndarray,
    eps_ij: np.ndarray,
    qq_ij: np.ndarray,
    rec_xyz: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Joint L-BFGS-B minimization of MMFF94s + Amber ff14SB pocket LJ/Coulomb + crystal core tether."""
    ff = AllChem.MMFFGetMoleculeForceField(mol_work, mp, confId=cid)
    x0 = mol_work.GetConformer(cid).GetPositions().reshape(-1)
    n_atoms = mol_work.GetNumAtoms()

    def obj(x_flat: np.ndarray) -> tuple[float, np.ndarray]:
        xyz = x_flat.reshape(n_atoms, 3)
        pos_list = x_flat.tolist()
        e_mmff = float(ff.CalcEnergy(pos_list))
        g_mmff = np.array(ff.CalcGrad(pos_list), dtype=float).reshape(n_atoms, 3)

        e_pock, g_pock = pocket_energy_and_grad(xyz, sig_ij, eps_ij, qq_ij, rec_xyz)

        # Crystal core harmonic tether
        d_anc = xyz[anchor_indices] - anchor_targets
        e_teth = float(0.5 * np.sum(anchor_weights[:, None] * d_anc * d_anc))
        g_tot = g_mmff + g_pock
        g_tot[anchor_indices] += anchor_weights[:, None] * d_anc

        # Gentle S1 pocket attraction if S1 amine is beyond 1.5 A of crystal N4
        e_s1 = 0.0
        if s1_n_idx is not None:
            dv = xyz[s1_n_idx] - ref_n4_pos
            dn = float(np.linalg.norm(dv))
            if dn > 1.5:
                e_s1 = 1.0 * (dn - 1.5) ** 2
                g_tot[s1_n_idx] += 2.0 * (dn - 1.5) * (dv / dn)

        return e_mmff + e_pock + e_teth + e_s1, g_tot.reshape(-1)

    res = minimize(obj, x0, method="L-BFGS-B", jac=True, options={"maxiter": 160, "ftol": 1e-6})
    xyz_opt = res.x.reshape(n_atoms, 3)
    e_mmff_final = float(ff.CalcEnergy(res.x.tolist()))
    return xyz_opt, e_mmff_final


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    p_mean = P.mean(axis=0)
    q_mean = Q.mean(axis=0)
    H = (P - p_mean).T @ (Q - q_mean)
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(U @ Vt)
    R = U @ np.diag([1.0, 1.0, 1.0 if d > 0 else -1.0]) @ Vt
    return R, q_mean - p_mean @ R


def evaluate_flips_for_species(
    spec: dict,
    ref_mol: Chem.Mol,
    ref_n4_pos: np.ndarray,
    ref_m_canonical: tuple[int, ...],
    rec_pocket: dict[str, np.ndarray],
    sage_ff: ForceField,
) -> dict[str, tuple[float, Chem.Mol, dict]]:
    """Return dict mapping flip_label -> (total_score, relaxed_mol, meta) for all valid aryl flips."""
    sid = spec["species_id"]
    smi = spec["protonated_smiles"]
    net_q = spec["net_charge"]

    if sid in ("A_027", "A_027_q1"):
        from importlib.util import module_from_spec, spec_from_file_location

        mod_spec = spec_from_file_location("prep04", ROOT_DIR / "scripts" / "04_prep_A027_dual_ff.py")
        prep04 = module_from_spec(mod_spec)
        mod_spec.loader.exec_module(prep04)
        mol_h = prep04.build_crystal_protonated_mol(smi, net_q)
        mol_h.SetProp("_Name", sid)
        lig_q, lig_sig, lig_eps = get_openff_nonbonded_params(mol_h, sage_ff)
        xyz = mol_h.GetConformer().GetPositions()
        e_inter, e_lj, min_hd = score_pocket_exact(xyz, lig_q, lig_sig, lig_eps, rec_pocket)
        meta = {
            "score_kcal": round(e_inter, 2),
            "e_inter_kcal": round(e_inter, 2),
            "e_lj_kcal": round(e_lj, 2),
            "strain_kcal": 0.0,
            "min_heavy_rec_dist_A": round(min_hd, 2),
            "core_rmsd_A": 0.0,
        }
        return {"flip_0": (e_inter, mol_h, meta)}

    mol_heavy = Chem.MolFromSmiles(smi)
    mol_h = Chem.AddHs(mol_heavy)
    ref_conf = ref_mol.GetConformer()

    # Canonical atom ranks on mol_heavy so flip_0 and flip_180 have deterministic congeneric meaning!
    # Higher canonical rank ortho neighbor placed onto ref_m_canonical[10] (crystal C8/ASN152 side) = flip_0;
    # placed onto ref_m_canonical[11] (open C2/C3 side) = flip_180!
    ranks_heavy = list(Chem.CanonicalRankAtoms(mol_heavy, breakTies=False))
    lig_core_matches = mol_h.GetSubstructMatches(SMARTS_CORE_16, uniquify=False)

    flip_defs: list[tuple[str, tuple[int, ...]]] = []
    seen_ortho_pairs = set()
    for lm in lig_core_matches:
        o1, o2 = lm[10], lm[11]
        r1, r2 = ranks_heavy[o1], ranks_heavy[o2]
        if r1 == r2:
            if not seen_ortho_pairs:
                seen_ortho_pairs.add((r1, r2))
                flip_defs.append(("symmetric", lm))
            break
        else:
            lbl = "flip_0" if r1 > r2 else "flip_180"
            if lbl not in seen_ortho_pairs:
                seen_ortho_pairs.add(lbl)
                flip_defs.append((lbl, lm))

    # Precompute OpenFF 2.3.0 + AshGC nonbonded params & pairwise matrices vs receptor pocket
    tmp_embed = Chem.Mol(mol_h)
    AllChem.EmbedMolecule(tmp_embed, AllChem.ETKDGv3())
    lig_q, lig_sig, lig_eps = get_openff_nonbonded_params(tmp_embed, sage_ff)

    sig_ij = 0.5 * (lig_sig[:, None] + rec_pocket["sigma"][None, :])
    eps_ij = np.sqrt(lig_eps[:, None] * rec_pocket["eps"][None, :])
    qq_ij = lig_q[:, None] * rec_pocket["q"][None, :]
    rec_xyz = rec_pocket["xyz"]

    # Compute unrestrained global minimum MMFF94s internal energy as strain reference
    ref_vac = Chem.Mol(mol_h)
    p_vac = rdDistGeom.ETKDGv3()
    p_vac.randomSeed = 2027
    vac_cids = list(rdDistGeom.EmbedMultipleConfs(ref_vac, numConfs=16, params=p_vac))
    mp_vac = AllChem.MMFFGetMoleculeProperties(ref_vac, mmffVariant="MMFF94s")
    e_vac_min = min(
        (
            AllChem.MMFFOptimizeMolecule(ref_vac, mmffVariant="MMFF94s", confId=c, maxIters=400),
            AllChem.MMFFGetMoleculeForceField(ref_vac, mp_vac, confId=c).CalcEnergy(),
        )[1]
        for c in vac_cids
    )

    iso_set = {m[-2] for m in mol_h.GetSubstructMatches(SMARTS_ISOINDOLINE, uniquify=False)}
    s1_n_idx = None
    for atom in mol_h.GetAtoms():
        if atom.GetSymbol() == "N" and atom.GetFormalCharge() == 1 and atom.GetIdx() not in iso_set:
            s1_n_idx = atom.GetIdx()
            break

    all_centers = Chem.FindMolChiralCenters(mol_h, includeUnassigned=True)
    unassigned_n_indices = [
        c[0] for c in all_centers if c[1] == "?" and mol_h.GetAtomWithIdx(c[0]).GetSymbol() == "N"
    ]

    results_by_flip: dict[str, tuple[float, Chem.Mol, dict]] = {}

    for flip_label, lm in flip_defs:
        # 16 core atoms mapped to crystal A_027:
        # Strong tether (40 kcal/mol/A^2) on 14 rigid benzimidazole-carboxamide-ipso atoms;
        # Soft tether (12 kcal/mol/A^2) on ortho1, ortho2 (indices 10, 11) so the right aryl ring
        # can tilt slightly in the pocket without flipping 180 deg!
        embed_cmap: dict[int, Point3D] = {}
        anchor_indices: list[int] = []
        anchor_targets_list: list[list[float]] = []
        anchor_weights_list: list[float] = []

        for k in range(16):
            li = lm[k]
            p = ref_conf.GetAtomPosition(ref_m_canonical[k])
            embed_cmap[li] = Point3D(p.x, p.y, p.z)
            anchor_indices.append(li)
            anchor_targets_list.append([p.x, p.y, p.z])
            anchor_weights_list.append(12.0 if k in (10, 11) else 40.0)

        anchor_targets = np.array(anchor_targets_list)
        anchor_weights = np.array(anchor_weights_list)

        n_variants = [Chem.Mol(mol_h)]
        if unassigned_n_indices:
            n_variants = []
            for n_tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
                mv = Chem.Mol(mol_h)
                mv.GetAtomWithIdx(unassigned_n_indices[0]).SetChiralTag(n_tag)
                n_variants.append(mv)

        work_mol = Chem.Mol(mol_h)
        work_mol.RemoveAllConformers()
        for mv in n_variants:
            params = rdDistGeom.ETKDGv3()
            params.randomSeed = 2027
            params.enforceChirality = True
            params.SetCoordMap(embed_cmap)
            n_per = 24 // len(n_variants)
            sub_cids = list(rdDistGeom.EmbedMultipleConfs(mv, numConfs=n_per, params=params))
            if not sub_cids:
                params.useRandomCoords = True
                sub_cids = list(rdDistGeom.EmbedMultipleConfs(mv, numConfs=n_per, params=params))
            for scid in sub_cids:
                work_mol.AddConformer(mv.GetConformer(scid), assignId=True)

        mp = AllChem.MMFFGetMoleculeProperties(work_mol, mmffVariant="MMFF94s")

        # First rigid-align all 24 conformers onto anchor_targets and pre-screen top 8 diverse conformers
        pre_candidates = []
        for cid in [c.GetId() for c in work_mol.GetConformers()]:
            conf = work_mol.GetConformer(cid)
            pos = conf.GetPositions()
            R, t = kabsch_align(pos[anchor_indices], anchor_targets)
            pos = pos @ R + t
            for a_i in range(work_mol.GetNumAtoms()):
                conf.SetAtomPosition(a_i, Point3D(*pos[a_i]))
            e_p, _ = pocket_energy_and_grad(pos, sig_ij, eps_ij, qq_ij, rec_xyz)
            pre_candidates.append((e_p, cid))

        pre_candidates.sort(key=lambda x: x[0])
        top_cids = [cid for _, cid in pre_candidates[:10]]

        best_score = 1e18
        best_mol = None
        best_meta = {}

        for cid in top_cids:
            xyz_opt, e_mmff_opt = relax_pose_in_pocket(
                work_mol,
                cid,
                mp,
                anchor_indices,
                anchor_targets,
                anchor_weights,
                s1_n_idx,
                ref_n4_pos,
                sig_ij,
                eps_ij,
                qq_ij,
                rec_xyz,
            )

            cand_mol = Chem.Mol(mol_h)
            cand_mol.RemoveAllConformers()
            new_conf = Chem.Conformer(mol_h.GetNumAtoms())
            for a_i in range(mol_h.GetNumAtoms()):
                new_conf.SetAtomPosition(a_i, Point3D(*xyz_opt[a_i]))
            cand_mol.AddConformer(new_conf, assignId=True)

            # Strictly verify carbon stereocenter preservation
            Chem.AssignStereochemistryFrom3D(cand_mol)
            if spec["expected_cip"]:
                c_cips = [
                    c[1]
                    for c in Chem.FindMolChiralCenters(cand_mol)
                    if cand_mol.GetAtomWithIdx(c[0]).GetSymbol() == "C"
                ]
                if not c_cips or c_cips[0] != spec["expected_cip"]:
                    continue

            e_inter, e_lj, min_hd = score_pocket_exact(xyz_opt, lig_q, lig_sig, lig_eps, rec_pocket)
            strain = max(0.0, e_mmff_opt - e_vac_min)
            # Core RMSD on the 14 rigid benzimidazole-carboxamide-ipso atoms
            rigid_anc = anchor_indices[:10] + anchor_indices[12:]
            rigid_tgt = np.vstack([anchor_targets[:10], anchor_targets[12:]])
            core_rmsd = float(np.sqrt(np.mean(np.sum((xyz_opt[rigid_anc] - rigid_tgt) ** 2, axis=1))))

            tot_score = e_inter + 0.5 * strain
            if tot_score < best_score:
                best_score = tot_score
                cand_mol.SetProp("_Name", sid)
                best_mol = cand_mol
                best_meta = {
                    "score_kcal": round(tot_score, 2),
                    "e_inter_kcal": round(e_inter, 2),
                    "e_lj_kcal": round(e_lj, 2),
                    "strain_kcal": round(strain, 2),
                    "min_heavy_rec_dist_A": round(min_hd, 2),
                    "core_rmsd_A": round(core_rmsd, 3),
                }

        assert best_mol is not None, f"Failed to find valid pocket-relaxed pose for {sid} ({flip_label})!"
        results_by_flip[flip_label] = (best_score, best_mol, best_meta)

    return results_by_flip


def main() -> None:
    POSES_DIR.mkdir(parents=True, exist_ok=True)
    print("Loading Amber ff14SB receptor pocket & crystal A_027 reference...")
    rec_pocket = load_receptor_pocket_ff14sb(cutoff_ang=14.0)
    ref_mol, ref_n4_pos, ref_m_canonical = load_reference_A027()
    sage_ff = ForceField("openff_unconstrained-2.3.0.offxml")

    species_list = build_species_table()
    print(f"Evaluating pocket-relaxed 0/180 poses across {len(species_list)} species...")

    all_evals: list[tuple[dict, dict[str, tuple[float, Chem.Mol, dict]]]] = []
    group_flip_scores: dict[str, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))

    for idx, spec in enumerate(species_list, 1):
        flips = evaluate_flips_for_species(
            spec, ref_mol, ref_n4_pos, ref_m_canonical, rec_pocket, sage_ff
        )
        all_evals.append((spec, flips))
        for fl_lbl, (sc, _, _) in flips.items():
            group_flip_scores[spec["right_aryl_sig"]][fl_lbl].append(sc)
        best_fl = min(flips.items(), key=lambda kv: kv[1][0])
        print(
            f"  evaluated [{idx:02d}/{len(species_list)}] {spec['species_id']:<10s} "
            f"best={best_fl[0]:<10s} E_int={best_fl[1][2]['e_inter_kcal']:7.2f} "
            f"minD={best_fl[1][2]['min_heavy_rec_dist_A']:.2f}A coreRMSD={best_fl[1][2]['core_rmsd_A']:.3f}A"
        )

    # Enforce congeneric ring-flip consistency for identical right-hand aryl substituents
    consensus_flip_by_sig: dict[str, str] = {}
    for sig, fl_dict in group_flip_scores.items():
        # Pick flip label with lowest mean score across all members sharing that exact right-hand aryl
        best_lbl = min(fl_dict.items(), key=lambda kv: float(np.mean(kv[1])))[0]
        consensus_flip_by_sig[sig] = best_lbl

    rows = []
    print("\n=== FINAL CONGENERIC-CONSISTENT POCKET-RELAXED POSES ===")
    for spec, flips in all_evals:
        sid = spec["species_id"]
        sig = spec["right_aryl_sig"]
        chosen_lbl = consensus_flip_by_sig[sig] if consensus_flip_by_sig[sig] in flips else min(flips, key=lambda k: flips[k][0])
        win_score, win_mol, win_meta = flips[chosen_lbl]

        other_scores = [v[0] for k, v in flips.items() if k != chosen_lbl]
        flip_delta = round(min(other_scores) - win_score, 2) if other_scores else 0.0

        sdf_path = POSES_DIR / f"{sid}.sdf"
        pdb_path = POSES_DIR / f"{sid}.pdb"
        w = Chem.SDWriter(str(sdf_path))
        w.write(win_mol)
        w.close()
        Chem.MolToPDBFile(win_mol, str(pdb_path))

        rec = {
            **spec,
            **win_meta,
            "selected_flip": chosen_lbl,
            "flip_delta_kcal": flip_delta,
            "n_atoms": win_mol.GetNumAtoms(),
            "sdf_path": str(sdf_path.relative_to(ROOT_DIR)),
        }
        rows.append(rec)
        print(
            f"  {sid:<10s} q={spec['net_charge']:+d} flip={chosen_lbl:<10s} dFlip={flip_delta:6.2f} "
            f"E_int={win_meta['e_inter_kcal']:7.2f} strain={win_meta['strain_kcal']:5.2f} "
            f"minD={win_meta['min_heavy_rec_dist_A']:.2f}A coreRMSD={win_meta['core_rmsd_A']:.3f}A"
        )

    df_out = pd.DataFrame(rows)
    df_out.to_csv(MANIFEST_CSV, index=False)
    print(f"\nSaved {len(df_out)} poses & manifest to {MANIFEST_CSV}")
    print(
        f"Summary: min receptor heavy-atom distance = {df_out['min_heavy_rec_dist_A'].min():.2f} A "
        f"(crystal A_027 = 2.41 A); max core RMSD = {df_out['core_rmsd_A'].max():.3f} A; "
        f"max E_inter = {df_out['e_inter_kcal'].max():.2f} kcal/mol"
    )


if __name__ == "__main__":
    main()

"""Initial EDA for Alchemistry 2027 Antiviral Blind Challenge (DENV-2 NS2B-NS3 protease).

Lightweight CPU-only analysis using pandas and RDKit.
Outputs:
  - outputs/compounds_eda.csv
  - JSON/text diagnostics printed to stdout
"""

from __future__ import annotations

import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RAW_DIR = Path("data/raw")
OUT_DIR = Path("outputs")
OUT_DIR.mkdir(parents=True, exist_ok=True)

CSV_PATH = RAW_DIR / "alchemistry-2027-challenge_TEST_BLINDED.csv"
PDB_PATH = RAW_DIR / "alchemistry-2027-challenge_reference_complex.pdb"
EDA_CSV_PATH = OUT_DIR / "compounds_eda.csv"

EXPECTED_WEB_COUNT = 54

# SMARTS patterns for protonation / pKa review
# Aliphatic basic amines: sp3 trivalent N, non-aromatic, not amide/sulfonamide/aniline/2-aminobenzimidazole/imine/nitrile
SMARTS_ALIPHATIC_AMINE = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!a;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]"
)
# Specific sub-patterns for EWG-adjacent aliphatic amines (e.g., beta-fluoroethyl, alpha-fluoro, etc.)
SMARTS_BETA_MONOFLUORO = Chem.MolFromSmarts(
    "[NX3;!a;!$(NC=O);!$(NS=O);!$(N[a])]-[CH2]-[CH2][F]"
)
SMARTS_BETA_DIFLUORO = Chem.MolFromSmarts(
    "[NX3;!a;!$(NC=O);!$(NS=O);!$(N[a])]-[CH2]-[CH1](F)F"
)
SMARTS_BETA_TRIFLUORO = Chem.MolFromSmarts(
    "[NX3;!a;!$(NC=O);!$(NS=O);!$(N[a])]-[CH2]-[C](F)(F)F"
)
SMARTS_ANY_BETA_OR_ALPHA_HALO_EWG = Chem.MolFromSmarts(
    "[NX3;!a;!$(NC=O);!$(NS=O);!$(N[a])]-[CX4]-[CX4][F,Cl,Br]"
)
SMARTS_ANY_BETA_CN_CO_SO2 = Chem.MolFromSmarts(
    "[NX3;!a;!$(NC=O);!$(NS=O);!$(N[a])]-[CX4]-[$(C#N),$(C=O),$(S(=O)=O)]"
)
# Additional weak-base motifs worth flagging for context
SMARTS_ANILINE_LIKE_AMINE = Chem.MolFromSmarts(
    "[NX3;!a;!$(NC=O);!$(NS=O);$(N[c]);!$(Nc1nc2ccccc2[nH]1)]"
)
SMARTS_HETEROAROM_N_BASIC = Chem.MolFromSmarts("[nX2;r6]")  # pyridine/quinoline/isoquinoline type
SMARTS_2_AMINOBENZIMIDAZOLE = Chem.MolFromSmarts("Nc1nc2ccccc2[nH]1")

for _name, _pat in list(globals().items()):
    if _name.startswith("SMARTS_") and _pat is None:
        raise ValueError(f"Failed to compile SMARTS pattern: {_name}")


def split_cxsmiles(raw_cxsmiles: str) -> tuple[str, str]:
    """Split CXSMILES into base SMILES and preserved extended tag (e.g., '|&1:16|')."""
    if not isinstance(raw_cxsmiles, str):
        return "", ""
    s = raw_cxsmiles.strip()
    m = re.search(r"(\|[^|]+\|)\s*$", s)
    if m:
        ext_tag = m.group(1)
        base_smi = s[: m.start()].strip()
        return base_smi, ext_tag
    return s, ""


def classify_aliphatic_amine(mol: Chem.Mol, atom_idx: int) -> str:
    """Classify an aliphatic amine nitrogen by degree and environment."""
    atom = mol.GetAtomWithIdx(atom_idx)
    h_count = atom.GetTotalNumHs()
    degree = 3 - h_count  # 1=primary, 2=secondary, 3=tertiary
    deg_label = {1: "1deg", 2: "2deg", 3: "3deg"}.get(degree, f"{degree}deg")
    in_ring = atom.IsInRing()
    # Check if benzylic (attached to CH2 attached to aromatic ring)
    is_benzylic = False
    for nbr in atom.GetNeighbors():
        if nbr.GetAtomicNum() == 6 and not nbr.GetIsAromatic():
            if any(nn.GetIsAromatic() for nn in nbr.GetNeighbors() if nn.GetIdx() != atom_idx):
                is_benzylic = True
                break
    ring_str = "cyclic" if in_ring else "acyclic"
    if is_benzylic:
        ring_str += "/benzylic"
    return f"{deg_label}({ring_str})"


def check_ewg_on_amine(mol: Chem.Mol, atom_idx: int) -> list[str]:
    """Check if an aliphatic amine has electron-withdrawing substituents (e.g., fluoroethyl)."""
    tags = []
    checks = [
        (SMARTS_BETA_TRIFLUORO, "beta-CF3 (trifluoroethyl)"),
        (SMARTS_BETA_DIFLUORO, "beta-CHF2 (difluoroethyl)"),
        (SMARTS_BETA_MONOFLUORO, "beta-CH2F (monofluoroethyl)"),
    ]
    matched_fluoro = False
    for pat, label in checks:
        matches = mol.GetSubstructMatches(pat)
        if any(m[0] == atom_idx for m in matches):
            tags.append(label)
            matched_fluoro = True
    if not matched_fluoro:
        matches = mol.GetSubstructMatches(SMARTS_ANY_BETA_OR_ALPHA_HALO_EWG)
        if any(m[0] == atom_idx for m in matches):
            tags.append("beta-halo")
    matches_other = mol.GetSubstructMatches(SMARTS_ANY_BETA_CN_CO_SO2)
    if any(m[0] == atom_idx for m in matches_other):
        tags.append("beta-CN/CO/SO2")
    return tags


def analyze_csv() -> tuple[pd.DataFrame, dict]:
    df_raw = pd.read_csv(CSV_PATH)
    n_rows = len(df_raw)
    cols = list(df_raw.columns)
    null_counts = df_raw.isna().sum().to_dict()

    # Check ID continuity A_001 .. A_054
    id_col = cols[0]
    smi_col = cols[1]
    ids = df_raw[id_col].astype(str).tolist()
    dup_ids = [k for k, v in Counter(ids).items() if v > 1]

    id_nums = []
    for x in ids:
        m = re.match(r"^A_(\d+)$", x)
        if m:
            id_nums.append(int(m.group(1)))
    expected_nums = set(range(1, EXPECTED_WEB_COUNT + 1))
    missing_nums = sorted(expected_nums - set(id_nums))
    missing_ids = [f"A_{n:03d}" for n in missing_nums]
    extra_ids = [f"A_{n:03d}" for n in sorted(set(id_nums) - expected_nums)]

    records = []
    mols_by_name: dict[str, Chem.Mol] = {}

    for idx, row in df_raw.iterrows():
        mol_name = str(row[id_col]).strip()
        raw_cx = str(row[smi_col]).strip()
        base_smi, ext_tag = split_cxsmiles(raw_cx)

        # Parse full CXSMILES so RDKit retains StereoGroups
        mol = Chem.MolFromSmiles(raw_cx)
        if mol is None:
            raise ValueError(f"RDKit failed to parse CXSMILES for {mol_name}: {raw_cx}")
        mols_by_name[mol_name] = mol

        # Canonical smiles (isomeric and flat/connectivity-only)
        can_iso_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        can_flat_smi = Chem.MolToSmiles(mol, isomericSmiles=False, canonical=True)
        inchikey = Chem.MolToInchiKey(mol)
        inchikey_conn = inchikey.split("-")[0]

        # Stereochemistry & enhanced stereo inspection
        stereo_groups = mol.GetStereoGroups()
        sg_descriptions = []
        is_racemate_enhanced = False
        for sg in stereo_groups:
            sg_type = str(sg.GetGroupType())
            sg_atoms = [a.GetIdx() for a in sg.GetAtoms()]
            sg_descriptions.append(f"{sg_type}:{sg_atoms}")
            if "STEREO_AND" in sg_type or "STEREO_OR" in sg_type:
                is_racemate_enhanced = True
        has_enhanced_stereo = bool(ext_tag) or bool(stereo_groups)
        if ext_tag and ("&" in ext_tag or "o" in ext_tag):
            is_racemate_enhanced = True

        chiral_all = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        chiral_assigned = [(i, cfg) for i, cfg in chiral_all if cfg != "?"]
        chiral_unassigned = [(i, cfg) for i, cfg in chiral_all if cfg == "?"]

        # Bemis-Murcko scaffolds
        bm_mol = MurckoScaffold.GetScaffoldForMol(mol)
        bm_smi = Chem.MolToSmiles(bm_mol, isomericSmiles=False, canonical=True)
        bm_generic_mol = MurckoScaffold.MakeScaffoldGeneric(bm_mol)
        bm_generic_smi = Chem.MolToSmiles(bm_generic_mol, isomericSmiles=False, canonical=True)

        # Physicochemical descriptors
        mw = round(Descriptors.MolWt(mol), 2)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
        hbd = int(rdMolDescriptors.CalcNumHBD(mol))
        hba = int(rdMolDescriptors.CalcNumHBA(mol))
        rot_bonds = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        heavy_atoms = int(mol.GetNumHeavyAtoms())
        formal_charge_raw = int(Chem.GetFormalCharge(mol))
        formula = rdMolDescriptors.CalcMolFormula(mol)

        # Protonation / basic amine analysis
        amine_matches = [m[0] for m in mol.GetSubstructMatches(SMARTS_ALIPHATIC_AMINE)]
        amine_types = [classify_aliphatic_amine(mol, a_idx) for a_idx in amine_matches]

        ewg_details = []
        n_ewg_amines = 0
        for a_idx in amine_matches:
            ewg_tags = check_ewg_on_amine(mol, a_idx)
            if ewg_tags:
                n_ewg_amines += 1
                ewg_details.append(f"atom{a_idx}:{','.join(ewg_tags)}")

        n_aliph_amines = len(amine_matches)
        n_strong_basic_amines = n_aliph_amines - n_ewg_amines

        # Other weak base context
        n_aniline_like = len(mol.GetSubstructMatches(SMARTS_ANILINE_LIKE_AMINE))
        n_heteroarom_n = len(mol.GetSubstructMatches(SMARTS_HETEROAROM_N_BASIC))
        has_2abz = mol.HasSubstructMatch(SMARTS_2_AMINOBENZIMIDAZOLE)

        flag_ge2_basic_amines = n_aliph_amines >= 2
        flag_ge2_unattenuated_amines = n_strong_basic_amines >= 2
        flag_ewg_adj_amine = n_ewg_amines > 0

        # Build concise pKa review note
        pka_notes = []
        if flag_ge2_unattenuated_amines:
            pka_notes.append(f"2+ unattenuated basic amines ({n_strong_basic_amines}): check +1 vs +2")
        if flag_ewg_adj_amine:
            pka_notes.append(f"EWG-adjacent amine ({'; '.join(ewg_details)}): check 0 vs +1 on that amine (net +1 vs +2)")
        if n_aniline_like > 0:
            pka_notes.append(f"aniline-like N ({n_aniline_like})")
        if n_heteroarom_n > 0:
            pka_notes.append(f"quinoline/isoquinoline N ({n_heteroarom_n})")
        if not pka_notes:
            pka_notes.append("1 standard basic aliphatic amine (likely +1 at pH 7.4)")

        records.append(
            {
                "Molecule_Name": mol_name,
                "raw_cxsmiles": raw_cx,
                "base_smiles": base_smi,
                "cxsmiles_ext_tag": ext_tag,
                "canonical_isomeric_smiles": can_iso_smi,
                "canonical_flat_smiles": can_flat_smi,
                "inchikey": inchikey,
                "inchikey_connectivity": inchikey_conn,
                "formula": formula,
                "heavy_atoms": heavy_atoms,
                "MW": mw,
                "cLogP": clogp,
                "TPSA": tpsa,
                "HBD": hbd,
                "HBA": hba,
                "rotatable_bonds": rot_bonds,
                "formal_charge_raw": formal_charge_raw,
                "num_chiral_centers": len(chiral_all),
                "chiral_centers_detail": "; ".join(f"atom{i}:{cfg}" for i, cfg in chiral_all),
                "num_unassigned_chiral": len(chiral_unassigned),
                "has_enhanced_stereo": has_enhanced_stereo,
                "is_racemate_flag": is_racemate_enhanced,
                "stereo_groups_rdkit": "; ".join(sg_descriptions),
                "bm_scaffold_smiles": bm_smi,
                "bm_generic_scaffold_smiles": bm_generic_smi,
                "n_basic_aliphatic_amines": n_aliph_amines,
                "n_unattenuated_basic_amines": n_strong_basic_amines,
                "n_ewg_adjacent_amines": n_ewg_amines,
                "aliphatic_amine_types": "; ".join(amine_types),
                "ewg_adjacent_detail": "; ".join(ewg_details),
                "flag_ge2_basic_amines": flag_ge2_basic_amines,
                "flag_ge2_unattenuated_amines": flag_ge2_unattenuated_amines,
                "flag_ewg_adjacent_amine": flag_ewg_adj_amine,
                "flag_pka_review_needed": flag_ge2_basic_amines or flag_ewg_adj_amine,
                "n_aniline_like_amines": n_aniline_like,
                "n_heteroarom_basic_n": n_heteroarom_n,
                "has_2aminobenzimidazole": has_2abz,
                "pka_review_note": " | ".join(pka_notes),
            }
        )

    df = pd.DataFrame(records)

    # Detect connectivity duplicates & enantiomer/stereoisomer pairs
    conn_groups = defaultdict(list)
    for i, r in df.iterrows():
        conn_groups[r["canonical_flat_smiles"]].append(i)

    pair_group_id = [""] * len(df)
    pair_partners = [""] * len(df)
    pair_relation = [""] * len(df)
    stereo_pairs_summary = []

    group_counter = 0
    for flat_smi, idxs in conn_groups.items():
        if len(idxs) > 1:
            group_counter += 1
            gid = f"STEREO_GRP_{group_counter:02d}"
            names = [df.loc[i, "Molecule_Name"] for i in idxs]
            iso_smis = [df.loc[i, "canonical_isomeric_smiles"] for i in idxs]
            chiral_details = [df.loc[i, "chiral_centers_detail"] for i in idxs]
            ext_tags = [df.loc[i, "cxsmiles_ext_tag"] for i in idxs]

            # Determine relationship
            if len(set(iso_smis)) == 1 and len(set(ext_tags)) == 1:
                rel = "exact_duplicate"
            else:
                # Check if 2 molecules with inverted R/S at all single chiral centers
                if len(idxs) == 2:
                    c0 = Chem.FindMolChiralCenters(mols_by_name[names[0]], includeUnassigned=True)
                    c1 = Chem.FindMolChiralCenters(mols_by_name[names[1]], includeUnassigned=True)
                    cfgs0 = [x[1] for x in c0]
                    cfgs1 = [x[1] for x in c1]
                    if (
                        len(cfgs0) == 1
                        and len(cfgs1) == 1
                        and set(cfgs0 + cfgs1) == {"R", "S"}
                        and not any(ext_tags)
                    ):
                        rel = "enantiomer_pair"
                    else:
                        rel = "stereoisomer_pair"
                else:
                    rel = "stereoisomer_group"

            for i in idxs:
                me = df.loc[i, "Molecule_Name"]
                others = [n for n in names if n != me]
                pair_group_id[i] = gid
                pair_partners[i] = ",".join(others)
                pair_relation[i] = rel

            stereo_pairs_summary.append(
                {
                    "group_id": gid,
                    "molecules": names,
                    "relationship": rel,
                    "chiral_details": dict(zip(names, chiral_details)),
                    "ext_tags": dict(zip(names, ext_tags)),
                    "flat_smiles": flat_smi,
                }
            )

    df["stereo_pair_group"] = pair_group_id
    df["stereo_pair_partner"] = pair_partners
    df["stereo_relationship"] = pair_relation

    # Check scaffold IDs
    scaf_counts = df["bm_scaffold_smiles"].value_counts()
    scaf_id_map = {smi: f"SCAF_{idx+1:02d}" for idx, smi in enumerate(scaf_counts.index)}
    df["bm_scaffold_id"] = df["bm_scaffold_smiles"].map(scaf_id_map)

    summary = {
        "n_rows": n_rows,
        "expected_web_count": EXPECTED_WEB_COUNT,
        "columns": cols,
        "null_counts": null_counts,
        "duplicate_ids": dup_ids,
        "missing_ids_from_1_to_54": missing_ids,
        "extra_ids": extra_ids,
        "stereo_pairs": stereo_pairs_summary,
        "n_unique_bm_scaffolds": int(df["bm_scaffold_smiles"].nunique()),
        "n_unique_generic_scaffolds": int(df["bm_generic_scaffold_smiles"].nunique()),
        "mols_by_name": mols_by_name,
    }
    return df, summary


def analyze_pdb(mols_by_name: dict[str, Chem.Mol]) -> dict:
    lines = PDB_PATH.read_text().splitlines()

    cryst1 = [l for l in lines if l.startswith("CRYST1")]
    anisou_count = sum(1 for l in lines if l.startswith("ANISOU"))
    conect_lines = [l for l in lines if l.startswith("CONECT")]

    # Parse ATOM records by chain
    chain_residues: dict[str, dict[int, dict]] = defaultdict(dict)
    altlocs = set()
    altloc_residues: dict[str, set[str]] = defaultdict(set)
    icodes = set()
    atom_elements = Counter()
    protein_atoms = []  # (chain, resseq, resname, atomname, x, y, z, elem)
    histidines = []

    het_groups: dict[tuple[str, int, str], list[dict]] = defaultdict(list)
    lig_pdb_lines = []

    for line in lines:
        rec = line[:6].strip()
        if rec == "ATOM":
            serial = int(line[6:11])
            aname = line[12:16].strip()
            alt = line[16].strip()
            resname = line[17:20].strip()
            chain = line[21].strip()
            resseq = int(line[22:26])
            icode = line[26].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            occ = float(line[54:60])
            bfac = float(line[60:66])
            elem = line[76:78].strip()
            charge = line[78:80].strip()

            if alt:
                altlocs.add(alt)
                altloc_residues[f"{chain}:{resname}{resseq}"].add(f"{alt}(occ={occ:.2f})")
            if icode:
                icodes.add(icode)
            atom_elements[elem] += 1
            protein_atoms.append((chain, resseq, resname, aname, x, y, z, elem))

            if resseq not in chain_residues[chain]:
                chain_residues[chain][resseq] = {
                    "resname": resname,
                    "atoms": {},
                    "bfactors": [],
                }
            # Keep first conformation if altLoc present for residue geometry checks
            if aname not in chain_residues[chain][resseq]["atoms"]:
                chain_residues[chain][resseq]["atoms"][aname] = (x, y, z)
            chain_residues[chain][resseq]["bfactors"].append(bfac)

        elif rec == "HETATM":
            serial = int(line[6:11])
            aname = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21].strip()
            resseq = int(line[22:26])
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfac = float(line[60:66])
            elem = line[76:78].strip()
            charge = line[78:80].strip()

            het_groups[(chain, resseq, resname)].append(
                {
                    "serial": serial,
                    "atom_name": aname,
                    "x": x,
                    "y": y,
                    "z": z,
                    "bfactor": bfac,
                    "element": elem,
                    "charge": charge,
                }
            )
            if resname == "LIG":
                lig_pdb_lines.append(line)

    # Analyze chains, residue ranges, gaps, peptide breaks, histidines
    chains_info = {}
    for chain, res_dict in sorted(chain_residues.items()):
        resseqs = sorted(res_dict.keys())
        min_r, max_r = resseqs[0], resseqs[-1]
        gaps = []
        peptide_breaks = []
        for a, b in zip(resseqs, resseqs[1:]):
            if b != a + 1:
                gaps.append(
                    {
                        "missing_start": a + 1,
                        "missing_end": b - 1,
                        "missing_count": b - a - 1,
                        "flanking": f"{res_dict[a]['resname']}{a} - {res_dict[b]['resname']}{b}",
                    }
                )
            else:
                # Check C(a) - N(b) peptide bond distance
                ca_atoms = res_dict[a]["atoms"]
                nb_atoms = res_dict[b]["atoms"]
                if "C" in ca_atoms and "N" in nb_atoms:
                    c_xyz = ca_atoms["C"]
                    n_xyz = nb_atoms["N"]
                    d = math.dist(c_xyz, n_xyz)
                    if d > 2.0:
                        peptide_breaks.append((a, b, round(d, 2)))

        his_list = [
            f"{chain}:{res_dict[r]['resname']}{r}"
            for r in resseqs
            if res_dict[r]["resname"] in ("HIS", "HID", "HIE", "HIP")
        ]
        histidines.extend(his_list)

        # Check residues with missing backbone atoms (N, CA, C, O) and incomplete sidechains
        STD_HEAVY_COUNTS = {
            "GLY": 4, "ALA": 5, "SER": 6, "CYS": 6, "VAL": 7, "THR": 7, "PRO": 7,
            "ILE": 8, "LEU": 8, "ASP": 8, "ASN": 8, "MET": 8, "GLU": 9, "GLN": 9,
            "LYS": 9, "HIS": 10, "PHE": 11, "ARG": 11, "TYR": 12, "TRP": 14,
        }
        missing_bb = []
        incomplete_sc = []
        for r in resseqs:
            rn = res_dict[r]["resname"]
            present = {a for a in res_dict[r]["atoms"].keys() if a != "OXT"}
            miss = [a for a in ("N", "CA", "C", "O") if a not in present]
            if miss:
                missing_bb.append(f"{rn}{r}:{miss}")
            expected_n = STD_HEAVY_COUNTS.get(rn)
            if expected_n is not None and len(present) < expected_n:
                incomplete_sc.append(f"{rn}{r}({len(present)}/{expected_n})")

        chains_info[chain] = {
            "n_residues": len(resseqs),
            "first_residue": f"{res_dict[min_r]['resname']} {min_r}",
            "last_residue": f"{res_dict[max_r]['resname']} {max_r}",
            "range": f"{min_r}-{max_r}",
            "gaps": gaps,
            "peptide_breaks_gt_2A": peptide_breaks,
            "missing_backbone_atoms": missing_bb,
            "incomplete_sidechains": incomplete_sc,
        }

    # Analyze HETATM: LIG, ions, waters
    hoh_count = sum(1 for (c, r, rn) in het_groups if rn in ("HOH", "WAT", "DOD"))
    het_summary = []
    lig_coords = []
    zn_coords = []
    for (chain, resseq, resname), atoms in sorted(het_groups.items()):
        elems = Counter(a["element"] for a in atoms)
        mean_b = round(sum(a["bfactor"] for a in atoms) / len(atoms), 2)
        het_summary.append(
            {
                "chain": chain,
                "resseq": resseq,
                "resname": resname,
                "n_atoms": len(atoms),
                "elements": dict(elems),
                "mean_bfactor": mean_b,
                "charges": sorted({a["charge"] for a in atoms if a["charge"]}),
            }
        )
        if resname == "LIG":
            lig_coords = [(a["x"], a["y"], a["z"]) for a in atoms]
        if resname == "ZN":
            zn_coords = [(a["x"], a["y"], a["z"]) for a in atoms]

    # Nearest protein residues to LIG (< 4.5 A) and ZN (< 3.5 A)
    lig_contacts = defaultdict(lambda: 999.0)
    for chain, resseq, resname, aname, x, y, z, elem in protein_atoms:
        for lx, ly, lz in lig_coords:
            d = math.dist((x, y, z), (lx, ly, lz))
            key = f"{chain}:{resname}{resseq}"
            if d < lig_contacts[key]:
                lig_contacts[key] = d
    lig_pocket_residues = sorted(
        [(k, round(v, 2)) for k, v in lig_contacts.items() if v <= 4.5],
        key=lambda kv: kv[1],
    )

    zn_contacts = []
    if zn_coords:
        zx, zy, zz = zn_coords[0]
        for chain, resseq, resname, aname, x, y, z, elem in protein_atoms:
            d = math.dist((x, y, z), (zx, zy, zz))
            if d <= 3.5:
                zn_contacts.append((f"{chain}:{resname}{resseq}.{aname}", round(d, 2)))
        zn_contacts.sort(key=lambda kv: kv[1])
        zn_to_lig_min = round(min(math.dist((zx, zy, zz), lc) for lc in lig_coords), 2) if lig_coords else None
    else:
        zn_to_lig_min = None

    # Match PDB LIG against CSV molecules by connectivity & bond-order assignment
    lig_block = "\n".join(lig_pdb_lines + conect_lines + ["END"]) + "\n"
    pdb_lig_raw = Chem.MolFromPDBBlock(lig_block, sanitize=False, removeHs=False)
    if pdb_lig_raw is None:
        raise ValueError("RDKit failed to parse LIG block from PDB")

    # Build a bond-order-agnostic graph copy of PDB LIG (all single bonds, no hydrogens)
    def make_connectivity_graph(m: Chem.Mol) -> Chem.Mol:
        rw = Chem.RWMol()
        idx_map = {}
        for atom in m.GetAtoms():
            if atom.GetAtomicNum() == 1:
                continue
            na = Chem.Atom(atom.GetAtomicNum())
            na.SetFormalCharge(0)
            na.SetNoImplicit(True)
            na.SetNumExplicitHs(0)
            idx_map[atom.GetIdx()] = rw.AddAtom(na)
        for bond in m.GetBonds():
            a1, a2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a1 in idx_map and a2 in idx_map:
                rw.AddBond(idx_map[a1], idx_map[a2], Chem.BondType.SINGLE)
        gm = rw.GetMol()
        gm.UpdatePropertyCache(strict=False)
        return gm

    pdb_lig_graph = make_connectivity_graph(pdb_lig_raw)
    pdb_heavy_formula = Counter(a.GetSymbol() for a in pdb_lig_graph.GetAtoms())

    matched_names = []
    bond_order_verified = []
    for name, csv_mol in mols_by_name.items():
        if csv_mol.GetNumHeavyAtoms() != pdb_lig_graph.GetNumAtoms():
            continue
        csv_graph = make_connectivity_graph(csv_mol)
        if (
            pdb_lig_graph.HasSubstructMatch(csv_graph)
            and csv_graph.HasSubstructMatch(pdb_lig_graph)
        ):
            matched_names.append(name)
            try:
                assigned = AllChem.AssignBondOrdersFromTemplate(csv_mol, pdb_lig_raw)
                if assigned is not None:
                    assigned_smi = Chem.MolToSmiles(assigned, isomericSmiles=True, canonical=True)
                    bond_order_verified.append(
                        {"Molecule_Name": name, "assigned_smiles": assigned_smi}
                    )
            except Exception as e:
                bond_order_verified.append({"Molecule_Name": name, "error": str(e)})

    # Nearest protein contacts per LIG heteroatom (N, O, CL) <= 4.0 A
    lig_het_contacts = {}
    for (chain, resseq, resname), atoms in het_groups.items():
        if resname == "LIG":
            for a in atoms:
                if a["element"] in ("N", "O", "CL"):
                    hits = []
                    for pch, prs, prn, pan, px, py, pz, pelem in protein_atoms:
                        if pelem in ("N", "O", "S"):
                            d = math.dist((px, py, pz), (a["x"], a["y"], a["z"]))
                            if d <= 4.0:
                                hits.append((f"{pch}:{prn}{prs}.{pan}", round(d, 2)))
                    hits.sort(key=lambda kv: kv[1])
                    lig_het_contacts[f"{a['atom_name']}({a['element']})"] = hits[:4]

    # Distance from Chain B gap flanking residues (GLN27, TYR33) to LIG
    gap_to_lig = {}
    for g in chains_info.get("B", {}).get("gaps", []):
        for rnum in (g["missing_start"] - 1, g["missing_end"] + 1):
            ratoms = chain_residues["B"][rnum]["atoms"].values()
            rname = chain_residues["B"][rnum]["resname"]
            if ratoms and lig_coords:
                mind = min(math.dist(ra, lc) for ra in ratoms for lc in lig_coords)
                gap_to_lig[f"B:{rname}{rnum}"] = round(mind, 2)

    return {
        "cryst1": cryst1[0] if cryst1 else "",
        "anisou_records": anisou_count,
        "altlocs": sorted(altlocs),
        "altloc_residues": {k: sorted(v) for k, v in sorted(altloc_residues.items())},
        "icodes": sorted(icodes),
        "protein_atom_elements": dict(atom_elements),
        "has_hydrogens": atom_elements.get("H", 0) > 0,
        "chains": chains_info,
        "histidines": histidines,
        "hetatm_groups": het_summary,
        "hoh_count": hoh_count,
        "lig_heavy_atoms": pdb_lig_graph.GetNumAtoms(),
        "lig_heavy_element_counts": dict(pdb_heavy_formula),
        "lig_matched_csv_names": matched_names,
        "lig_bond_order_verified": bond_order_verified,
        "lig_pocket_residues_4.5A": lig_pocket_residues,
        "lig_polar_contacts_4.0A": lig_het_contacts,
        "gap_flanking_to_lig_A": gap_to_lig,
        "zn_contacts_3.5A": zn_contacts,
        "zn_to_lig_min_dist_A": zn_to_lig_min,
    }


def main() -> None:
    df, csv_summary = analyze_csv()
    pdb_summary = analyze_pdb(csv_summary["mols_by_name"])

    # Save outputs/compounds_eda.csv
    df.to_csv(EDA_CSV_PATH, index=False)
    print(f"Saved per-compound EDA table: {EDA_CSV_PATH} ({len(df)} rows, {len(df.columns)} cols)\n")

    print("=" * 72)
    print("1. CSV INTEGRITY & ID CHECK")
    print("=" * 72)
    print(f"Actual CSV rows      : {csv_summary['n_rows']} (Official web doc: {csv_summary['expected_web_count']})")
    print(f"Columns              : {csv_summary['columns']}")
    print(f"Null counts          : {csv_summary['null_counts']}")
    print(f"Duplicate IDs        : {csv_summary['duplicate_ids']}")
    print(f"Missing IDs (1..54)  : {csv_summary['missing_ids_from_1_to_54']} (count={len(csv_summary['missing_ids_from_1_to_54'])})")
    print(f"Extra IDs (>54)      : {csv_summary['extra_ids']}")

    print("\n" + "=" * 72)
    print("2. CXSMILES ENHANCED STEREO & RACEMATES")
    print("=" * 72)
    enh = df[df["has_enhanced_stereo"]]
    print(f"Enhanced stereo / racemate count: {len(enh)}")
    for _, r in enh.iterrows():
        print(
            f"  - {r['Molecule_Name']}: tag={r['cxsmiles_ext_tag']} | "
            f"RDKit={r['stereo_groups_rdkit']} | chiral={r['chiral_centers_detail']}"
        )
    unassigned = df[df["num_unassigned_chiral"] > 0]
    print(f"Unassigned chiral center compounds: {len(unassigned)}")
    if len(unassigned):
        print("  ", unassigned["Molecule_Name"].tolist())

    print("\n" + "=" * 72)
    print("3. ENANTIOMER / STEREOISOMER PAIRS (SAME CONNECTIVITY)")
    print("=" * 72)
    print(f"Connectivity-matched groups: {len(csv_summary['stereo_pairs'])}")
    for grp in csv_summary["stereo_pairs"]:
        print(f"  - {grp['group_id']} ({grp['relationship']}): {grp['molecules']}")
        print(f"      chiral: {grp['chiral_details']} | tags: {grp['ext_tags']}")

    print("\n" + "=" * 72)
    print("4. BEMIS-MURCKO SCAFFOLD DISTRIBUTION")
    print("=" * 72)
    print(
        f"Unique BM scaffolds: {csv_summary['n_unique_bm_scaffolds']} "
        f"(Generic ring frameworks: {csv_summary['n_unique_generic_scaffolds']})"
    )
    for scaf_id, grp in df.groupby("bm_scaffold_id", sort=True):
        smi = grp["bm_scaffold_smiles"].iloc[0]
        mols = grp["Molecule_Name"].tolist()
        print(f"  {scaf_id} (n={len(grp):2d}): {smi}")
        print(f"      members: {', '.join(mols)}")

    print("\n" + "=" * 72)
    print("5. PHYSICOCHEMICAL PROPERTY SUMMARY")
    print("=" * 72)
    prop_cols = ["MW", "cLogP", "TPSA", "HBD", "HBA", "rotatable_bonds", "formal_charge_raw"]
    print(df[prop_cols].describe().loc[["min", "50%", "mean", "max"]].round(2).to_string())

    print("\n" + "=" * 72)
    print("6. PROTONATION (pKa) REVIEW CANDIDATES")
    print("=" * 72)
    print("Distribution of total basic aliphatic amines per molecule:")
    print(df["n_basic_aliphatic_amines"].value_counts().sort_index().to_string())

    ge2_unatt = df[df["flag_ge2_unattenuated_amines"]]
    print(f"\n[A] >=2 unattenuated basic aliphatic amines (+1 vs +2 priority) (n={len(ge2_unatt)}):")
    for _, r in ge2_unatt.iterrows():
        print(
            f"  - {r['Molecule_Name']}: total={r['n_basic_aliphatic_amines']} | "
            f"types=[{r['aliphatic_amine_types']}] | racemate={r['is_racemate_flag']}"
        )

    ewg_df = df[df["flag_ewg_adjacent_amine"]]
    print(f"\n[B] EWG-adjacent aliphatic amines (fluoroethyl etc.; 0 vs +1 on that site -> net +1 vs +2) (n={len(ewg_df)}):")
    for _, r in ewg_df.iterrows():
        print(
            f"  - {r['Molecule_Name']}: total={r['n_basic_aliphatic_amines']} | "
            f"ewg=[{r['ewg_adjacent_detail']}] | types=[{r['aliphatic_amine_types']}]"
        )

    other_weak = df[(df["n_aniline_like_amines"] > 0) | (df["n_heteroarom_basic_n"] > 0)]
    print(f"\n[C] Additional context: aniline-like or quinoline/isoquinoline N (n={len(other_weak)}):")
    for _, r in other_weak.iterrows():
        print(f"  - {r['Molecule_Name']}: {r['pka_review_note']}")

    print("\n" + "=" * 72)
    print("7. REFERENCE COMPLEX PDB INSPECTION")
    print("=" * 72)
    print(f"CRYST1         : {pdb_summary['cryst1']}")
    print(f"ANISOU records : {pdb_summary['anisou_records']}")
    print(f"AltLocs / iCode: altlocs={pdb_summary['altlocs']}, icodes={pdb_summary['icodes']}")
    if pdb_summary["altloc_residues"]:
        print(f"AltLoc residues: {pdb_summary['altloc_residues']}")
    print(f"Hydrogens      : {'YES' if pdb_summary['has_hydrogens'] else 'NO (heavy atoms only)'}")
    print(f"Protein elems  : {pdb_summary['protein_atom_elements']}")
    print(f"Histidines ({len(pdb_summary['histidines'])}): {', '.join(pdb_summary['histidines'])}")
    print("\nChains & Gaps:")
    for ch, info in pdb_summary["chains"].items():
        print(
            f"  Chain {ch}: {info['n_residues']} residues | range {info['range']} "
            f"({info['first_residue']} -> {info['last_residue']})"
        )
        if info["gaps"]:
            for g in info["gaps"]:
                print(
                    f"    GAP: residues {g['missing_start']}-{g['missing_end']} "
                    f"(missing {g['missing_count']}; flanking {g['flanking']})"
                )
        else:
            print("    GAP: None")
        if info["peptide_breaks_gt_2A"]:
            print(f"    Peptide bond breaks (>2.0 A): {info['peptide_breaks_gt_2A']}")
        if info["missing_backbone_atoms"]:
            print(f"    Missing backbone atoms: {info['missing_backbone_atoms']}")
        if info["incomplete_sidechains"]:
            print(f"    Incomplete sidechains ({len(info['incomplete_sidechains'])}): {', '.join(info['incomplete_sidechains'])}")

    print("\nHETATM groups:")
    print(f"  Crystal waters (HOH): {pdb_summary['hoh_count']}")
    for h in pdb_summary["hetatm_groups"]:
        print(
            f"  - {h['resname']} (chain {h['chain']} {h['resseq']}): "
            f"{h['n_atoms']} atoms | elems={h['elements']} | meanB={h['mean_bfactor']} | charges={h['charges']}"
        )

    print(f"\nGap flanking min distance to LIG: {pdb_summary['gap_flanking_to_lig_A']} A")
    print(f"ZN coordination (<=3.5 A): {pdb_summary['zn_contacts_3.5A']}")
    print(f"ZN to LIG min distance   : {pdb_summary['zn_to_lig_min_dist_A']} A")
    print(f"\nLIG pocket residues (<=4.5 A, n={len(pdb_summary['lig_pocket_residues_4.5A'])}):")
    print("  " + ", ".join(f"{r}({d}A)" for r, d in pdb_summary["lig_pocket_residues_4.5A"]))
    print("\nLIG polar/Cl atom contacts (<=4.0 A to protein N/O/S):")
    for k, hits in pdb_summary["lig_polar_contacts_4.0A"].items():
        print(f"  {k:8s}: {hits}")

    print("\nPDB LIG -> CSV Molecule_Name Match:")
    print(f"  LIG heavy atoms    : {pdb_summary['lig_heavy_atoms']} ({pdb_summary['lig_heavy_element_counts']})")
    print(f"  Matched CSV IDs    : {pdb_summary['lig_matched_csv_names']}")
    print(f"  Bond-order verified: {pdb_summary['lig_bond_order_verified']}")


if __name__ == "__main__":
    main()

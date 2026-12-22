#!/usr/bin/env python
"""
08a — R-group decomposition of the 55 species onto the 2-aminobenzimidazole-5-carboxamide core.

Every species in the test set is  core(6-X) + left amine (L) + right anilide aryl (R).
This script recovers that (L, X, R) lattice coordinate for each species so that the
perturbation network (08b) can be built from single-dimension moves instead of blind MCS.

Decomposition (bonds broken, using the 16-atom planar scaffold from 07a):
  L : exocyclic 2-amino N  ->  its non-core neighbour      (the cationic amine arm)
  X : substituent on core c:14 (position 6 of benzimidazole; Cl for 51/55, F for 2)
  R : amide C(=O) -> N(H)                                  (the anilide / isoindoline head)

Outputs
  outputs/network/rgroups_55.csv    one row per species: L/X/R smiles + sizes + charges
"""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "outputs" / "ligands_55_manifest.csv"
OUT_DIR = ROOT / "outputs" / "network"
OUT_CSV = OUT_DIR / "rgroups_55.csv"

# Same 16-atom planar scaffold used for pose generation in 07a (keeps indices consistent).
SMARTS_CORE_16 = Chem.MolFromSmarts(
    "[NX3:1]([c:2]1[nX2:3][c:4]2[cH:5][c:6]([CX3:7](=[OX1:8])[NX3H1:9]"
    "[c:10]([c,n:11])[c,n:12])[cH:13][c:14][c:15]2[nH:16]1)"
)
# 0-based positions inside the match tuple
I_NAMINE, I_C2, I_N3, I_C3A, I_C4, I_C5, I_CO, I_O, I_NH, I_CIPSO = range(10)
I_C7, I_C6 = 12, 13  # c:13 (CH) and c:14 (halogen-bearing carbon)

DUMMY = "[*]"


def _frag_smiles(mol: Chem.Mol, bond_idx: int, keep_predicate) -> tuple[str, int]:
    """Cut one bond, return (canonical smiles, heavy atom count) of the fragment we keep.

    FragmentOnBonds tags each dummy with the index of the severed atom as an isotope,
    which would make chemically identical R-groups compare as different strings. We
    clear the isotope so the canonical SMILES is a true group identity.
    """
    frag = Chem.FragmentOnBonds(mol, [bond_idx], addDummies=True)
    pieces = Chem.GetMolFrags(frag, asMols=True, sanitizeFrags=False)
    for piece in pieces:
        if keep_predicate(piece):
            Chem.SanitizeMol(piece, catchErrors=True)
            for atom in piece.GetAtoms():
                if atom.GetAtomicNum() == 0:
                    atom.SetIsotope(0)
            smi = Chem.MolToSmiles(piece, isomericSmiles=True, canonical=True)
            heavy = sum(1 for a in piece.GetAtoms() if a.GetAtomicNum() > 1)
            return smi, heavy - 1  # discount the dummy
    raise RuntimeError("fragment not found")


def _has_benzimidazole(m: Chem.Mol) -> bool:
    return m.HasSubstructMatch(Chem.MolFromSmarts("c1nc2ccccc2[nH]1"))


def formal_charge_of_fragment(smi: str) -> int:
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return 0
    return sum(a.GetFormalCharge() for a in m.GetAtoms())


def decompose(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparsable: {smiles}")
    match = mol.GetSubstructMatch(SMARTS_CORE_16)
    if not match:
        raise ValueError(f"core not matched: {smiles}")

    core_set = set(match)

    # ---- L : exocyclic amine arm hanging off the 2-amino nitrogen -------------
    n_amine = mol.GetAtomWithIdx(match[I_NAMINE])
    l_nbrs = [
        nb.GetIdx()
        for nb in n_amine.GetNeighbors()
        if nb.GetIdx() not in core_set and nb.GetAtomicNum() > 1
    ]
    if len(l_nbrs) != 1:
        raise ValueError(f"expected 1 L-arm on 2-amino N, got {len(l_nbrs)}: {smiles}")
    l_bond = mol.GetBondBetweenAtoms(match[I_NAMINE], l_nbrs[0]).GetIdx()
    l_smi, l_heavy = _frag_smiles(mol, l_bond, lambda m: not _has_benzimidazole(m))

    # ---- X : halogen on the fused benzo ring ---------------------------------
    # The benzimidazole N-H tautomer admits two equivalent core matches, so the
    # halogen is not reliably on the c:14 position of the match. Scan the whole
    # benzo ring instead; the series carries exactly one such halogen (or none).
    benzo = [match[i] for i in (I_C3A, I_C4, I_C5, I_C7, I_C6, 14)]
    halogens = [
        nb.GetSymbol()
        for idx in benzo
        for nb in mol.GetAtomWithIdx(idx).GetNeighbors()
        if nb.GetIdx() not in core_set and nb.GetSymbol() in ("F", "Cl", "Br", "I")
    ]
    if len(halogens) > 1:
        raise ValueError(f"expected <=1 core halogen, got {halogens}: {smiles}")
    x_label = halogens[0] if halogens else "H"

    # ---- R : anilide head, cut at the amide C(=O)-N bond ---------------------
    r_bond = mol.GetBondBetweenAtoms(match[I_CO], match[I_NH]).GetIdx()
    r_smi, r_heavy = _frag_smiles(mol, r_bond, lambda m: not _has_benzimidazole(m))

    heavy_total = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return {
        "L_smiles": l_smi,
        "L_heavy": l_heavy,
        "L_charge": formal_charge_of_fragment(l_smi),
        "X": x_label,
        "R_smiles": r_smi,
        "R_heavy": r_heavy,
        "R_charge": formal_charge_of_fragment(r_smi),
        "n_heavy": heavy_total,
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(MANIFEST.open()))

    out_rows = []
    for r in rows:
        d = decompose(r["protonated_smiles"])
        out_rows.append(
            {
                "species_id": r["species_id"],
                "molecule_name": r["molecule_name"],
                "role": r["role"],
                "net_charge": int(r["net_charge"]),
                "expected_cip": r["expected_cip"],
                "smiles": r["protonated_smiles"],
                **d,
            }
        )

    # sanity: fragment charges must reconstruct the species net charge
    bad = [
        r["species_id"]
        for r in out_rows
        if r["L_charge"] + r["R_charge"] != r["net_charge"]
    ]
    if bad:
        raise SystemExit(f"charge reconstruction failed for: {bad}")

    with OUT_CSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    l_counts = Counter(r["L_smiles"] for r in out_rows)
    r_counts = Counter(r["R_smiles"] for r in out_rows)
    x_counts = Counter(r["X"] for r in out_rows)

    print(f"wrote {OUT_CSV.relative_to(ROOT)}  ({len(out_rows)} species)")
    print(f"\ndistinct L (left amine arms) : {len(l_counts)}")
    for smi, n in l_counts.most_common():
        members = [r["species_id"] for r in out_rows if r["L_smiles"] == smi]
        print(f"  {n:>2}x  {smi:<34} {','.join(members)}")
    print(f"\ndistinct X (core 6-substituent) : {dict(x_counts)}")
    print(f"\ndistinct R (anilide heads) : {len(r_counts)}")
    for smi, n in r_counts.most_common():
        members = [r["species_id"] for r in out_rows if r["R_smiles"] == smi]
        print(f"  {n:>2}x  {smi:<40} {','.join(members)}")


if __name__ == "__main__":
    main()

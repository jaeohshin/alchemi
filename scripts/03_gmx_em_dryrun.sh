#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RECEPTOR_PDB="${1:-${ROOT_DIR}/data/prepared/receptor_clean_capped.pdb}"
WORK_DIR="${2:-${ROOT_DIR}/outputs/gmx_em_dryrun}"
IONS_MDP="${ROOT_DIR}/configs/ions.mdp"
EM_MDP="${ROOT_DIR}/configs/em.mdp"

rm -rf "${WORK_DIR}"
mkdir -p "${WORK_DIR}"
cd "${WORK_DIR}"

echo "=== [1/6] gmx pdb2gmx (Amber99SB-ILDN + TIP3P) ==="
gmx pdb2gmx \
  -f "${RECEPTOR_PDB}" \
  -o processed.gro \
  -p topol.top \
  -i posre.itp \
  -ff amber99sb-ildn \
  -water tip3p \
  -ignh

echo "=== [2/6] gmx editconf (dodecahedron box, d=1.0 nm) ==="
gmx editconf \
  -f processed.gro \
  -o boxed.gro \
  -c -d 1.0 -bt dodecahedron

echo "=== [3/6] gmx solvate (TIP3P) ==="
gmx solvate \
  -cp boxed.gro \
  -cs spc216.gro \
  -o solvated.gro \
  -p topol.top

echo "=== [4/6] gmx grompp + genion (neutralize + 0.15 M NaCl) ==="
gmx grompp \
  -f "${IONS_MDP}" \
  -c solvated.gro \
  -p topol.top \
  -o ions.tpr \
  -maxwarn 1

echo "SOL" | gmx genion \
  -s ions.tpr \
  -o solv_ions.gro \
  -p topol.top \
  -pname NA -nname CL \
  -neutral -conc 0.15

echo "=== [5/6] gmx grompp + mdrun (Energy Minimization, CPU) ==="
gmx grompp \
  -f "${EM_MDP}" \
  -c solv_ions.gro \
  -p topol.top \
  -o em.tpr

gmx mdrun -deffnm em -ntmpi 1 -ntomp 8

echo "=== [6/6] Extract Potential Energy Summary ==="
echo "Potential" | gmx energy -f em.edr -o em_potential.xvg

echo ""
echo "=== EM CONVERGENCE SUMMARY ==="
grep -E "Steepest Descents|Potential Energy|Maximum force|Norm of force" em.log
tail -n 12 topol.top


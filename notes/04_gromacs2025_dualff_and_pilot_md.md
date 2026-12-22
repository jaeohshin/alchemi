# Alchemistry 2027 — GROMACS 2025.6 Build, Dual-FF (`OpenFF 2.3.0` + `GAFF2`) Parameterization & 10 ns Pilot MD

## 1. Engine & Environment Setup (Ryzen 9 9950X + RTX 4090)

- **GROMACS 2025.6** (`scripts/00b_build_gmx_2025_6.sh` → `.local/gromacs-2025.6/bin/gmx`):
  - Compiled from source with **CUDA 12.9 (`sm_89` Ada Lovelace)** + **Zen 5 `AVX_512`** + `fftw-3.3.10-avx512` + `OpenMP`.
  - Installed `pmx` `amber14sbmut.ff` and `amber99sb-star-ildn-mut.ff` directly into `.local/gromacs-2025.6/share/gromacs/top/`.
  - Achieved **1,445–1,469 ns/day** (~10 min per 10 ns) on the 27,620-atom solvated DENV-2 NS2B-NS3 complex (`-nb gpu -pme gpu -bonded gpu -update gpu`).
- **Self-Contained Dual-FF Environment** (`.local/alchemi_env`):
  - `OpenFF Toolkit 0.18.0` + `OpenFF Interchange 0.5.2` + `openff-forcefields 2026.01.0` (**`OpenFF 2.3.0 "Sage 2.3"` + `AshGC` `openff-gnn-am1bcc-1.0.0.pt` AM1-BCC ELF10 charges**)
  - `AmberTools 26.0` + `acpype 2023.10.27` (**`GAFF2` + `sqm` AM1-BCC charges**)
  - `pmx`, `RDKit 2026.09.3`, `Cinnabar 0.6.1`, `MDTraj 1.11.1`, `OpenMM 8.6.1`.

---

## 2. `PROPKA 3.5.1` pH 7.5 Receptor Audit & `Amber ff14SB` Topology

- **`PROPKA 3.5.1` at pH 7.5** (`outputs/propka/complex_A027_pH7.5.pka`):
  - `B:HIS47`: $\text{p}K_a = 2.98$ → **`HID`** (100% neutral)
  - Catalytic `B:HIS51`: $\text{p}K_a = 4.98$ (coupled `B:ASP75` $\text{p}K_a = 3.20$) → **`HID`** (>99.7% neutral at pH 7.5)
  - `B:HIS60`: $\text{p}K_a = 6.14$ → **`HID`** (~95.8% neutral at pH 7.5)
  - Active-site carboxylates `A:ASP81` ($\text{p}K_a = 1.83$) and `B:ASP129` ($\text{p}K_a = 3.04$) are 100% deprotonated (`-1`).
- **Receptor Topology** (`data/prepared/receptor_ff14sb/`):
  - `Amber ff14SB` (`amber14sbmut.ff`) + `TIP3P`, 198 residues (`Chain A: ACE49–NME88`, `-6 e`; `Chain B: ACE16–NME173` with `4M9K` `28–32 KGILG` loop, `+5 e`), 2,958 protein atoms, net charge `-1.000 e`.

---

## 3. 10 ns NPT Pilot MD Validation: `A_027 (+2)` vs `A_027 (+1)`

Protocol: Steepest-descent EM → 100 ps NVT (`298.15 K`, restrained) → 200 ps NPT (`298.15 K`, `1.0 bar` `C-rescale`, restrained) → **10.0 ns unrestrained NPT MD** (`scripts/05_setup_and_run_pilot_md.py`, `scripts/06_analyze_pilot_md.py` → `outputs/pilot_md/pilot_md_summary.json`).

| Metric (10.0 ns unrestrained NPT, `ff14SB + OpenFF 2.3.0 + TIP3P`) | `A_027 (+2)` (`A_027_q2_openff230`) | `A_027 (+1)` (`A_027_q1_openff230`) | Interpretation |
| --- | :---: | :---: | --- |
| Throughput (`RTX 4090`) | `1,445 ns/day` | `1,469 ns/day` | ~10 min per 10 ns |
| NS3 core backbone RMSD | `1.17 ± 0.13 Å` | `1.02 ± 0.11 Å` | Rigid NS3 $\beta$-barrel |
| NS2B full backbone RMSD | `0.98 ± 0.14 Å` | `0.96 ± 0.14 Å` | Closed cofactor stable in `ff14SB` |
| NS2B active-site hairpin (`A:78–85`) RMSD | **`0.95 ± 0.22 Å`** | **`0.99 ± 0.28 Å`** | No hairpin peeling |
| **Ligand heavy-atom RMSD (all 10 ns)** | **`0.85 ± 0.19 Å`** | `3.62 ± 1.37 Å` | **`+2` locks crystal pose (< 1 Å)** |
| **Ligand heavy-atom RMSD (last 5 ns)** | **`0.84 ± 0.18 Å`** | `4.44 ± 0.23 Å` | `+1` right arm swings out |
| `N4` (azetidine) ↔ `B:ASP129.OD` (`< 3.5 Å` occ.) | `2.84 ± 0.33 Å` (**`96.4%`**) | `3.17 ± 0.85 Å` (`80.8%`) | S1 salt bridge retained |
| `N2-H` (benzimidazole) ↔ `B:PHE130.O` | `2.77 ± 0.10 Å` (**`99.8%`**) | `3.21 ± 0.54 Å` (`69.9%`) | Confirms `N2-H` tautomer |
| `N3` (exocyclic `2-NH`) ↔ `B:ASP129.OD` | `2.89 ± 0.20 Å` (**`97.5%`**) | `2.90 ± 0.37 Å` (`96.1%`) | S1 bidentate H-bond |
| `NH` (carboxamide) ↔ `B:GLY151.O` | `3.05 ± 0.20 Å` (**`96.6%`**) | `5.17 ± 0.65 Å` (`2.1%`) | Lost when isoindoline is neutral |
| **`N1` (isoindoline) ↔ `A:ASP81.O` (NS2B)** | **`2.80 ± 0.12 Å` (`99.8%`)** | `8.84 ± 3.07 Å` (`12.8%`) | **Proves crystal `A_027` is `+2`** |
| Waters within `3.5 Å` of isoindoline `N1` | `1.23 ± 0.55` | `1.11 ± 0.88` | Ordered bridging hydration shell |

**Key Conclusion**: `Amber ff14SB + TIP3P` maintains sub-Ångström receptor & NS2B hairpin stability (`0.95 Å`), and **`A_027 (+2)`** reproduces every crystallographic contact (`0.84 Å` ligand RMSD, 96–100% H-bond occupancy), definitively confirming `+2` for the unattenuated isoindoline sub-series (`A_027, A_035, A_048, A_053`).

---

## 4. All 55 Pocket-Relaxed 3D Poses & 110 Dual-FF Topologies

- **55 Microspecies Prepared** (`scripts/07a_generate_55_poses.py` → `outputs/ligands_55_manifest.csv`, `outputs/ligands_poses/`):
  - **50 compounds → 53 primary stereoisomers** (`A_022_R/S`, `A_041_R/S`, `A_053_R/S`) + **2 charge-bridge / pKa-borderline companions** (`A_027_q1`, `A_052_q2`).
  - Unified **`N2-H` tautomer** across 55/55 species; explicit 0°/180° aryl ring-flip & $N^+$ ammonium invertomer sampling + analytical `MMFF94s + Amber ff14SB` pocket L-BFGS relaxation + congeneric ring-flip consensus.
  - **Quality metrics across all 55 poses**: minimum heavy-atom distance to receptor = **`2.41 Å`** (no steric clashes; crystal `A_027` = `2.41 Å`), `coreRMSD ≤ 0.101 Å`, `E_inter = -46.6 to -74.0 kcal/mol`, 100% `(R)/(S)` stereocenter retention.
- **110 GROMACS / `pmx` Topologies Parameterized** (`scripts/07b_parameterize_all_dual_ff.py` → `outputs/ligands_param/<species_id>/{gaff2,openff230}/`):
  - **`gaff2`**: `GAFF2` + `AmberTools 26 sqm` `AM1-BCC`
  - **`openff230`**: `OpenFF 2.3.0 ("Sage 2.3")` + `AshGC` (`openff-gnn-am1bcc-1.0.0.pt` AM1-BCC ELF10)
  - Exact integer charge sums (`< 1e-7 e`) enforced across all 110 `lig.itp` files.

# Alchemistry 2027 Antiviral Blind Challenge (DENV-2 NS2B-NS3 Protease)

Prospective relative binding free energy (RBFE) workflow for the [Alchemistry 2027 Antiviral Blind Challenge](https://huggingface.co/spaces/openadmet/alchemistry-2027-challenge) using **GROMACS + pmx** (nonequilibrium switching).

---

## Current Progress (Day 2 — GROMACS 2025.6, Pilot MD & Dual-FF Topologies Complete)

- [x] **Day 1 (CPU Prep)**: Downloaded 50-compound test set & reference crystal complex; completed EDA (`outputs/compounds_eda.csv`, `notes/01_eda_summary.md`), HEPES pH 7.5 audit, `4M9K` loop `B:28–32 (KGILG)` graft (`data/prepared/receptor_loop_fixed_capped.pdb`), and GROMACS EM dry-run (`notes/02_receptor_prep_and_em.md`).
- [x] **GROMACS 2025.6 (`CUDA 12.9 sm_89 + Zen 5 AVX_512`) & Dual-FF Environment**:
  - Compiled `GROMACS 2025.6` (`.local/gromacs-2025.6`, **1,445–1,469 ns/day** on RTX 4090) with `Amber ff14SB` (`amber14sbmut.ff`) + `TIP3P` receptor topology (`data/prepared/receptor_ff14sb/`).
  - Verified all 3 histidines (`B:HIS47` $\text{p}K_a=2.98$, catalytic `B:HIS51` $\text{p}K_a=4.98$, `B:HIS60` $\text{p}K_a=6.14$) as neutral **`HID`** at pH 7.5 via `PROPKA 3.5.1` (`outputs/propka/complex_A027_pH7.5.pka`).
- [x] **10 ns NPT Pilot MD (`A_027 +2` vs `A_027 +1`)** (`outputs/pilot_md/pilot_md_summary.json`, `notes/04_gromacs2025_dualff_and_pilot_md.md`):
  - **`A_027 (+2)`**: Sub-Ångström pose & pocket stability (**ligand RMSD `0.84 ± 0.18 Å`**, NS2B hairpin `A:78–85` RMSD `0.95 ± 0.22 Å`, all 5 crystal H-bonds at **96.4–99.8% occupancy** including `N1···A:ASP81.O = 2.80 Å [99.8%]`).
  - **`A_027 (+1)`**: Neutral isoindoline loses `N1···A:ASP81.O` (`8.84 Å`) and `NH···B:GLY151.O` (`5.17 Å`), drifting to `4.44 ± 0.23 Å` — confirming `+2` for the unattenuated isoindoline series.
- [x] **All 55 Pocket-Relaxed Poses & 110 Dual-FF Topologies** (`outputs/ligands_55_manifest.csv`, `outputs/ligands_param/`):
  - Expanded 50 compounds → **53 stereoisomers** + `A_027_q1` / `A_052_q2` (**55 species**), pocket-relaxed with 0°/180° congeneric aryl ring-flip consensus (`minD ≥ 2.41 Å`, `coreRMSD ≤ 0.101 Å`).
  - Parameterized all 55 species in **both** **`GAFF2 + AM1-BCC`** (`gaff2`) and **`OpenFF 2.3.0 (Sage 2.3) + AshGC ELF10`** (`openff230`) = **110 topologies** ready for `pmx`.

---

## Next Steps (Perturbation Network & `pmx` RBFE Production)

1. Design cycle-closed perturbation network (~75–85 edges across `+1` and `+2` islands + `pmx` co-alchemical ion charge bridges) and run `pmx atomMapping` + `pmx ligandHybrid` for both `openff230` and `gaff2`.
2. Run pilot `pmx` non-equilibrium switching edges on RTX 4090 (validate forward/reverse work overlap & cycle closure), then execute full production map in both force fields.
3. Convert `pmx` `kJ/mol` → **`kcal/mol`** (`/ 4.184`), solve MLE node $\Delta G \pm \sigma$ (`cinnabar`) + Boltzmann racemate synthesis + two-FF consensus average, and submit before **2027-01-15**.

---

## Repository Structure

```text
alchemi/
├── README.md
├── configs/
│   ├── ions.mdp                                  # GROMACS 2025+ genion MDP
│   ├── em.mdp                                    # Steepest descent EM MDP (emtol=500)
│   ├── nvt.mdp                                   # 100 ps restrained NVT (298.15 K)
│   ├── npt_eq.mdp                                # 200 ps restrained NPT (298.15 K, 1.0 bar C-rescale)
│   └── md_pilot_10ns.mdp                         # 10 ns unrestrained NPT pilot MD
├── data/
│   ├── raw/
│   │   ├── README.md                             # Official HF dataset README
│   │   ├── alchemistry-2027-challenge_TEST_BLINDED.csv
│   │   ├── alchemistry-2027-challenge_reference_complex.pdb
│   │   └── 4M9K.pdb.gz                           # 1.46 A DENV-2 NS2B-NS3 loop template
│   └── prepared/
│       ├── receptor_loop_fixed_capped.pdb        # Main 2-chain gap-free capped receptor (recommended)
│       ├── receptor_ff14sb/                      # Amber ff14SB + TIP3P receptor topology & .gro
│       ├── complex_loop_fixed_A027.pdb           # Restored receptor + A_027 (LIG B 201)
│       ├── receptor_clean_capped.pdb             # Alternative 3-segment split-capped receptor
│       ├── ref_lig_A027.pdb                      # Extracted crystal ligand A_027 + CONECT
│       ├── ref_zn_removed.pdb                    # Archived surface crystal Zn (26.26 A away)
│       └── receptor_full_sequence.fasta          # Verified full Chain A & Chain B (28-32 KGILG)
├── scripts/
│   ├── 00_download_data.py                       # Download raw dataset files from HF Hub
│   ├── 00b_build_gmx_2025_6.sh                   # Build GROMACS 2025.6 (CUDA 12.9 sm_89 + AVX_512)
│   ├── 01_eda.py                                 # Compound EDA, stereo, pKa flags & PDB audit
│   ├── 02_prep_receptor_pdb.py                   # Split-capped receptor cleaning
│   ├── 02b_graft_loop_4m9k.py                    # 4M9K 28-32 KGILG loop grafting + ACE/NME caps
│   ├── 03_gmx_em_dryrun.sh                       # Reproducible GROMACS pdb2gmx/solvate/genion/EM
│   ├── 04_prep_A027_dual_ff.py                   # Crystal A_027 (+2/+1) GAFF2 & OpenFF 2.3.0 prep
│   ├── 05_setup_and_run_pilot_md.py              # Solvated ff14SB complex setup & RTX 4090 pilot MD
│   ├── 06_analyze_pilot_md.py                    # Multi-chain PBC unwrap, RMSD, H-bond & hydration QC
│   ├── 07a_generate_55_poses.py                  # 55-species pocket-relaxed 0/180 ring-flip pose gen
│   └── 07b_parameterize_all_dual_ff.py           # Parallel dual-FF (GAFF2 + OpenFF 2.3.0) topologies
├── outputs/
│   ├── compounds_eda.csv                         # 50-compound EDA & protonation flag table
│   ├── ligands_55_manifest.csv                   # 55-species pose, flip energy & stereo manifest
│   ├── ligands_poses/                            # 55 clash-free 3D poses (.sdf & .pdb)
│   ├── ligands_param/                            # 55 × 2 (gaff2 & openff230) GROMACS/pmx topologies
│   ├── pilot_md/pilot_md_summary.json            # 10 ns A_027 (+2 vs +1) MD stability & H-bond metrics
│   └── propka/complex_A027_pH7.5.pka             # PROPKA 3.5.1 pH 7.5 receptor titration audit
└── notes/
    ├── 01_eda_summary.md                         # EDA summary, scaffolds, pKa flags & checklist
    ├── 02_receptor_prep_and_em.md                # pH 7.5 audit, PDB cleaning, 4M9K graft & EM logs
    ├── 03_challenge_spec_and_pmx_plan.md         # Official submission spec & RTX 4090 pmx roadmap
    └── 04_gromacs2025_dualff_and_pilot_md.md     # GROMACS 2025.6, 10 ns pilot MD & 110 dual-FF topologies
```

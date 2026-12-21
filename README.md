# Alchemistry 2027 Antiviral Blind Challenge (DENV-2 NS2B-NS3 Protease)

Prospective relative binding free energy (RBFE) workflow for the [Alchemistry 2027 Antiviral Blind Challenge](https://huggingface.co/spaces/openadmet/alchemistry-2027-challenge) using **GROMACS + pmx** (nonequilibrium switching).

---

## Current Progress (Day 1 — CPU Laptop Prep Complete)

- [x] Downloaded official 50-compound test set, reference crystal structure, and dataset README from Hugging Face (`openadmet/alchemistry-2027-antiviral-blind-challenge`).
- [x] Completed full cheminformatics & PDB EDA (`scripts/01_eda.py` → `outputs/compounds_eda.csv`, `notes/01_eda_summary.md`):
  - Verified finalized **50 compounds** (4 Tris pH 8.5 compounds `A_003, A_011, A_013, A_024` withdrawn on 2026-12-07; all 50 scored compounds measured in **HEPES pH 7.5**).
  - Preserved CXSMILES enhanced stereo tags (`|&1:...|`) for **3 racemates** (`A_022`, `A_041`, `A_053` → **53 stereoisomers** total) and identified **2 enantiomer pairs** (`A_001/A_010`, `A_017/A_038`).
  - Matched PDB `LIG B 201` (27 heavy atoms) **100% to `A_027`** and established the crystal-supported **`N2-H` 2-aminobenzimidazole tautomer** (`N2···B:PHE130.O = 2.41 Å`).
  - Flagged pH 7.5 protonation states: **4 likely `+2`** (`A_027, A_035, A_048, A_053`), **1 critical `+1`/`+2` borderline** (`A_052`, `-CH2CH2F`), and **45 likely `+1`**.
- [x] Cleaned receptor & restored missing Chain B loop `28–32 (KGILG)` by grafting from **1.46 Å crystal structure `4M9K`** (anchor backbone RMSD `0.342 Å`, clash-free `2.97 Å` clearance; `scripts/02b_graft_loop_4m9k.py`).
  - Removed crystallization-buffer surface `ZN C 101` (26.26 Å from `LIG`), `ANISOU`, and `B:VAL57` altLoc B.
  - Assigned all 3 histidines (`B:HIS47`, catalytic `B:HIS51`, `B:HIS60`) to **`HID`** from H-bond geometry and capped termini with neutral `ACE`/`NME`.
- [x] Verified gap-free 2-chain receptor (`data/prepared/receptor_loop_fixed_capped.pdb`) end-to-end in **GROMACS 2021.4** (`Amber99SB-ILDN + TIP3P`, dodecahedron `282.7 nm³`, **27,620 atoms**, net protein charge `-1 e`):
  - Steepest Descent EM converged in **1,571 steps** (`Epot = -4.393e+05 kJ/mol`, `Fmax = 495.1 kJ/mol/nm`, post-EM junction peptide bonds `Q27.C–K28.N = 1.338 Å`, `G32.C–Y33.N = 1.322 Å`).
- [x] Assembled visualization-ready restored complex (`data/prepared/complex_loop_fixed_A027.pdb`) and verified S1/S2 H-bond network in PyMOL.

---

## Repository Structure

```text
alchemi/
├── README.md
├── configs/
│   ├── ions.mdp                                  # GROMACS genion MDP
│   └── em.mdp                                    # Steepest descent EM MDP (emtol=500)
├── data/
│   ├── raw/
│   │   ├── README.md                             # Official HF dataset README
│   │   ├── alchemistry-2027-challenge_TEST_BLINDED.csv
│   │   ├── alchemistry-2027-challenge_reference_complex.pdb
│   │   └── 4M9K.pdb.gz                           # 1.46 A DENV-2 NS2B-NS3 loop template
│   └── prepared/
│       ├── receptor_loop_fixed_capped.pdb        # Main 2-chain gap-free capped receptor (recommended)
│       ├── complex_loop_fixed_A027.pdb           # Restored receptor + A_027 (LIG B 201)
│       ├── receptor_clean_capped.pdb             # Alternative 3-segment split-capped receptor
│       ├── ref_lig_A027.pdb                      # Extracted crystal ligand A_027 + CONECT
│       ├── ref_zn_removed.pdb                    # Archived surface crystal Zn (26.26 A away)
│       └── receptor_full_sequence.fasta          # Verified full Chain A & Chain B (28-32 KGILG)
├── scripts/
│   ├── 00_download_data.py                       # Download raw dataset files from HF Hub
│   ├── 01_eda.py                                 # Compound EDA, stereo, pKa flags & PDB audit
│   ├── 02_prep_receptor_pdb.py                   # Split-capped receptor cleaning
│   ├── 02b_graft_loop_4m9k.py                    # 4M9K 28-32 KGILG loop grafting + ACE/NME caps
│   └── 03_gmx_em_dryrun.sh                       # Reproducible GROMACS pdb2gmx/solvate/genion/EM
├── outputs/
│   └── compounds_eda.csv                         # 50-compound EDA & protonation flag table
└── notes/
    ├── 01_eda_summary.md                         # EDA summary, scaffolds, pKa flags & checklist
    ├── 02_receptor_prep_and_em.md                # pH 7.5 audit, PDB cleaning, 4M9K graft & EM logs
    └── 03_challenge_spec_and_pmx_plan.md         # Official submission spec & RTX 4090 pmx roadmap
```

---

## Next Steps (Day 2 — RTX 4090 Desktop)

See [`notes/03_challenge_spec_and_pmx_plan.md`](notes/03_challenge_spec_and_pmx_plan.md) for full details:

1. Run **10–20 ns pilot MD** of `data/prepared/complex_loop_fixed_A027.pdb` (`A_027` in `+2` vs `+1`) to confirm shallow-pocket stability, NS2B hairpin retention, and pocket hydration; cross-check `B:HIS51` with `PROPKA` at pH 7.5.
2. Generate all **53 stereoisomers** (3 racemates expanded, unified `N2-H` tautomer, pH 7.5 protonation) aligned to `data/prepared/ref_lig_A027.pdb` via MCS + 0°/180° ring-flip screening for asymmetric aryl substituents.
3. Parameterize ligands (`acpype` GAFF2 + AM1-BCC), build cycle-closed perturbation network (`+1` and `+2` islands + `pmx` co-alchemical ion bridges), and run `pmx` nonequilibrium switching (~1.5–2 h/edge on RTX 4090).
4. Convert `pmx` outputs from `kJ/mol` to **`kcal/mol`** (`/ 4.184`), estimate 50 per-compound $\Delta G \pm \sigma$ via MLE (`cinnabar`) + Boltzmann racemate synthesis, and submit baseline before the **2027-01-15** interim deadline.

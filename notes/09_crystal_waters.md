# 09 — Crystallographic waters: what the PDB says, and what our runs do

Written 2026-12-23, to settle rule 0 of `notes/08`. The question was whether to
restore crystallographic waters into a reference complex that arrived with every
`HOH` stripped. It turned out to have a sharper answer than expected, and also to
have uncovered a defect in our own runs.

---

## 1. There is no DENV ligand complex to copy waters from

A survey of every DENV NS2B-NS3 protease entry in the PDB (12 protease-domain
entries, found two independent ways — a sequence search at 40% identity within
*Dengue* taxonomy, and a text search for an "NS2B" polymer entity) returns:

- **no non-peptidic small-molecule active-site inhibitor complex, for any
  serotype.** The only active-site ligand complexes are `3U1J` (aprotinin, a
  protein inhibitor, 1.80 Å) and `3U1I` (covalent peptide aldehyde
  Bz-Nle-Lys-Arg-Arg-al, 2.30 Å). The three allosteric-inhibitor entries
  `6MO0`/`6MO1`/`6MO2` have **zero waters modelled**.
- **no benzimidazole or aminobenzimidazole** anywhere in a DENV protease entry.
  A substructure search for the core within *Dengue* returns only NS5 RdRp
  fragment entries.

So "restore the waters from the ligand complex" was never an option: the entry
does not exist.

**What does exist, and is better.** The same chemotype — 2-aminobenzimidazole
with an amide linker and a basic saturated-amine substituent — has
high-resolution structures on the **ZIKV ortholog**, from the ASAP Discovery /
XChem campaign: `7H2I` (1.32 Å), `7H1I` (1.41 Å), `7HPD` (1.63 Å), `7I9O`
(1.96 Å), `7IA4`/`7IAC` (2.1 Å), with waters modelled, at resolutions no DENV
ligand complex reaches. Differences to keep in mind: DENV-2 has **Phe130** where
ZIKV has Tyr130 (the backbone carbonyl acceptor is conserved, the hydroxyl is
not) and **Pro132** where ZIKV has Ala132.

Sources: Ni et al., *Nat Commun* 16:8930 (2025), doi:10.1038/s41467-025-63602-z;
Kenton et al., *bioRxiv* 2025, doi:10.1101/2025.06.19.660642; Noble, Seh, Chao,
Shi, *J Virol* 86:438 (2012), doi:10.1128/JVI.06225-11; Yildiz et al., *ACS Chem
Biol* 8:2744 (2013), doi:10.1021/cb400612h.

## 2. Four recurrent sites; only one is buried

Across 13 superposed protein copies, 182 waters fall within 4.2 Å of the
S1/S2/catalytic residue set, clustering into 85 sites of which 44 recur in two
or more independent entries. Four matter:

| site | held by | SASA (open / closed frame) | fate under a substrate-like ligand |
|---|---|---|---|
| **C1** | Ser163 OG, Leu149 O, Ala164 O, Asn152 N, Gly151 N | **0% / 0%** | none — it is ~7 Å *below* the S1 floor, nearest ligand atom 6.3–7.7 Å |
| **C12** | Asp75 OD1, Val72 O, NS2B Asp81 O | 34% / 20% | **bridges** ligand → protein |
| **C8** | Tyr150 OH, Phe130 O | 13% / 20% | displaced by the P1 group (1.6 Å from the P1 Arg in `3U1I`) |
| **C4** | His51 NE2, Ser135 OG, Pro132 O | 22% / 30% | displaced — it is the nucleophilic/deacylating water |

C1 recurs in 8 DENV entries across 3 serotypes **and** in every ZIKV complex
checked, with B-factors well below the mean water B of its structure. It is an
interior water of the fold, not a pocket water.

C12 is the one with a ligand-mediating role, and it is reproduced in three
independent systems: `3U1I` (P2 Arg → water → NS2B Asp81 O 3.08, Val72 O 2.77,
Asp75 OD1 3.42), and ZIKV `7IA4`/`7IAC`, where the **isoindoline NH** contacts
the protein through a water at the same position (ligand N 3.06–3.08 → water →
Val72 O 2.69/2.75, Asp75 OD1 2.84/2.76). The published narratives for that
series do not mention the water; it is in the coordinates, not the text.

## 3. Our reference complex is in the CLOSED conformation

This matters, because in an open DENV-2 frame the NS2B partner of C12 is not
present at all and the whole S2/S3 question is moot. Measured in
`data/raw/alchemistry-2027-challenge_reference_complex.pdb`:

| structure | NS2B modelled | min NS2B → ligand | contacts < 4.5 Å |
|---|---|---|---|
| `3U1I` (DENV-3, closed) | 40–100 | 3.23 Å | Asp75, **Asp81, Gly82**, His51, Thr83 |
| **ours** | 50–87 | **3.19 Å** | **Asp81, Gly82, Ser83** |
| `7H2I` (ZIKV fragment) | 50–88 | 3.50 Å | Met51 only |
| `2FOM`, `9XVJ` (DENV-2) | 43–96 | no ligand | — |

Our ligand touches the same NS2B residues as the closed DENV-3 complex, at the
same distance. **A caution against the metric we tried first:** the minimum
NS2B → Ser135 OG distance does *not* separate open from closed — `3U1I` gives
10.96 Å, the ZIKV complexes 10.83–10.96 Å, ours 11.11 Å, against 12.3–12.5 Å
for the open apo entries. NS2B wraps S2/S3, not the catalytic serine, so a
threshold on that distance is meaningless. The ligand-contact test is the one
that discriminates.

Residue identities at every named site were checked in our own topology and all
twelve match (Leu149, Tyr150, Gly151, Asn152, Ser163, Ala164, Val72, Asp75,
NS2B Asp81, NS2B Ser83, Phe130, Asp129), and our ligand's contacts reproduce the
ZIKV binding mode: Asp129 OD1 2.83, Phe130 O 2.41, Gly151 O 3.07, Asn152 OD1
3.32, Tyr161 OH 3.57 Å.

---

## 4. MEASURED DEFECT: the buried site is filled in one end state and not the other

`scripts/09s_conserved_waters.py` looks for each site in our own equilibrated
structures. Over 12 complex frames (6 edges, both force fields):

| site | occupied | reading |
|---|---|---|
| **C1** | **5/12** | the rest are 5.9–6.7 Å away, i.e. nothing there |
| **C12** | 11/12 (0.92–1.73 Å) | bulk solvent reaches it, as its 20–34% exposure predicts |
| **C8** | 0/12 | displaced by the ligand — exactly as the crystal survey predicts |
| **C4** | borderline, 1.54–2.86 Å | a water is near but not at the centre; not over-read |

**C1 is occupied in one end state and empty in the other in 3 of 6 edges**
(`A_002__A_020:openff230:r1`, `A_002__A_050:gaff2:r1`,
`A_018__A_035:gaff2:r1`). Both end states are grompp'd from the **same**
`em.gro`, so the initial water placement is identical: this is a difference the
alchemical change did not ask for.

**It is not a snapshot artefact.** For the two edges whose complex trajectories
survive, the whole 6 ns was read, 151 and 101 frames:

| run | leg | frames occupied | distinct waters | first entry |
|---|---|---|---|---|
| `A_018__A_035:gaff2:r1` | eq0 (state A) | **120/151 (79%)** | 1 | frame 5 |
| `A_018__A_035:gaff2:r1` | eq1 (state B) | **0/151 (0%)** | — | never |
| `A_002__A_050:openff230:r1` | eq0 | 0/101 | — | never |
| `A_002__A_050:openff230:r1` | eq1 | 1/101 | 1 | frame 74, gone by 75 |

So in `A_018__A_035` a **single** water enters at 0.2 ns and stays for the rest
of state A's equilibration, and in state B's equilibration nothing ever comes
within 5.2 Å. Entry is rare — one lasting event in four trajectories — and once
in, the water does not leave. That is what a 0 Å² site looks like under plain
MD: `gmx solvate` and a rare early entry decide the occupancy, and nothing
afterwards corrects it.

**What this does and does not explain.** It does *not* explain the A_050
complex-reverse drift: `A_020__A_050` has the worst drift of any edge (4.16σ)
with C1 occupied in **both** end states, while `A_018__A_035`, which has the
clean 0.22σ drift, is the edge with the starkest C1 split. Tempting to connect;
the data says no.

**Two errors made getting here, recorded so they are not repeated.** The first
check ignored the periodic box and reported `A_018__A_035`'s site partners
20 Å apart, making an occupied site look empty — the minimum-image convention is
not optional when the site is defined by atoms from two chains. The second
counted a site at 1.73 Å against the same site at 1.22 Å as a presence/absence
difference between end states, which turned one real finding into three; the
script now requires one side to be beyond 3.0 Å before it calls a split.

---

## 5. Where this leaves rule 0 of `notes/08`

The draft was "do not restore them, and say so". That is still right for the
pocket, and now for a measured reason rather than an argued one: C8 and C4 are
displaced by the ligand, C12 is filled by bulk solvent in 11 of 12 frames, and
`09r` finds no persistent enclosed void anywhere within 6 Å of the ligand.

But **C1 is outside that radius** — `09r` could not have seen it, and did not —
and it is not being handled. Three options, none of them yet taken:

1. **Place it explicitly** in every leg before solvation, from the superposed
   crystal position, and let it equilibrate. It is equidistant from every
   ligand in a congeneric series, so it should largely cancel in ΔΔG; the point
   is to make it cancel *reliably* rather than appear in half the end states.
2. **Leave it, and check** whether ΔΔG moves. Cheap to test on one edge both
   ways, and the only option that produces a number.
3. **Leave it, and say nothing** — which is the current state and the only
   clearly wrong one, because the occupancy is already inconsistent *within*
   single edges.

Option 1 is a change to `09a` of the same kind as `--minimise-end-states`:
structural, affects every edge, and makes a run incomparable with the 12 already
finished. It should be measured the same way before it is adopted, and that is
the user's call.

C12 is worth a second thought even though it is being filled: if the azetidine
and pyrrolidine substituents differ in how far they reach toward the
Asp75/NS2B-Asp81 cluster, some ligands in the series will contact it directly
and others through this water. That is a displacement/retention switch *within*
a congeneric series, which is the case RBFE handles worst. Nothing measured yet
says it is happening here; it is a place to look.

---

## 6. What the literature says, and the one paper that is our exact stack

Verification marks: **[FT]** = full text read here; **[2°]** = number quoted in a
full text but attributed to a paper we could not open; **[⚠]** = unverified.

### The default is "retain" — stated as a checklist item with no criterion

Hahn et al. 2022, the protein-ligand benchmark best-practices paper co-authored
by Gapsys, Tresadern, Schindler and Mobley — the people whose protocol this is —
has as a literal checklist line: *"Without removing crystallographic waters and
ions, solvate the complex or embed it in a membrane."* **[FT]** Schindler et al.
2020 (Merck benchmark): *"all crystal waters were retained."* **[FT, chemRxiv
preprint; the published JCIM wording unverified]** Ross et al. 2023 and the
OpenFE 2026 assessment both retain all, the latter issuing it as a rule to
outside contributors.

**Gapsys et al. 2020 — the paper this project follows — is silent in print and
case-by-case in practice.** Its Methods say only that boxes were solvated with
TIP3P. But the `protLig_benchmark` README in the pmx repo says `protein_amber/`
holds *"co-crystallized waters and ions"* **if available**, and the deposited
files carry 345 (pde2), 318 (bace_hunt), 221 (ptp1b) … down to 5 (p38), with
**four systems — cdk2, cmet, jnk1, tyk2 — shipping no water file at all**.
So 9 of 13 retained, 4 retained none, and "we followed Gapsys et al." does not
settle anything. **[FT]**

### Behera et al. 2025 — same group, same engine, and it measured our question

**J Chem Inf Model 2025;65(13):6927–6938, [doi:10.1021/acs.jcim.5c00947](https://doi.org/10.1021/acs.jcim.5c00947),
PMC12264970.** Behera, Hahn, Wilson, Marsili, Tresadern, Gapsys, de Groot —
GROMACS + pmx non-equilibrium, 23 targets, 80 activity-cliff pairs, 3 replicas.
Full text read here; every number below is verbatim from it. **[FT]**

> *"To assess the impact of crystal waters on RBFE accuracy, we repeated the
> entire free energy calculation protocol after removing all crystal water
> molecules… Removing the crystal waters from the 'Best set' leads to a
> significant increase in the AUE from **1.29 ± 0.12 to 1.75 ± 0.13 kcal/mol**
> (n = 80)."* — i.e. *"removal of crystal water reduces the accuracy by ~0.5
> kcal/mol."*

And the number that speaks directly to our own measurement:

> *"Using the default scaling factor of 0.57 for van der Waals radii during
> water placement, **`gmx solvate` accurately predicted only 29 ± 16% of crystal
> water positions in the binding site**"* (1 Å cutoff). Reducing the scaling
> factor *"plateaued at 42 ± 13%"*. After 5 ns of equilibration it rises to
> *"up to ~60%"*, against *"the ~80% retention rate of crystal waters"*.

They also report that after resolution, **n_Wat — waters within 5 Å of the
ligand — is the structural feature with the largest impact on AUE**, and
recommend by name: *"incorporate the SOLVATE hydration tool into the workflow,
particularly when water molecules are absent."* SOLVATE/WarPP/WaterDock predict
60–75% of positions against `gmx solvate`'s 29%, and *"a brief equilibration
period had minimal impact on these water position predictions."* On the
low-n_Wat subset SOLVATE moves AUE from 1.94 ± 0.15 to 1.54 ± 0.16 (n = 68) —
and, importantly for us, *"slightly better accuracy observed without crystal
water."*

**This gives rule 0 a fourth option that was not on the list: place the waters
with a tool built for it rather than with `gmx solvate` or by hand.** It is the
option the reference group recommends, and it does not need a crystal complex we
do not have.

### 6 ns of plain MD will not fill a buried site — measured, not argued

Ge, Wych, Samways, Wall, Essex & Mobley, **J Chem Theory Comput
2022;18(3):1359–1381, [doi:10.1021/acs.jctc.1c00590](https://doi.org/10.1021/acs.jctc.1c00590),
PMC9241631** **[FT]**. Ten systems, all crystal waters stripped, then MD, BLUES
and GCMC tested on whether they come back. Plain MD: **60% (6/10)** — with
**70 ns blocks extended to 700 ns**. HSP90 with one ligand: *"unbiased MD cannot
rehydrate any of the three sites even with much longer simulation times
(700 ns)."* HSP90 2XJG: the one successful MD run needed **145.5 million force
evaluations** (~290 ns) against grand's 0.7 million.

And the finding that kills structure-based triage: *"inspection of experimental
crystal structures provides **no clear indication** as to which buried waters in
the binding sites will be difficult to rehydrate in simulations."* The reason no
paper gives a B-factor or occupancy cutoff is also theirs: *"crystallographic
water molecules are typically deposited at 100% occupancy even when density is
relatively weak"*; *"water occupancies are typically not refined in order to
avoid overfitting."*

**Our C1 measurement is this failure mode exactly.** One entry at 0.2 ns in four
6-ns trajectories, zero exits, occupancy then frozen for the rest of the run —
that is a site whose exchange time is longer than the simulation, and 5/12
occupancy sits inside the 29–60% band Behera measured for `gmx solvate`.
Per Otting, Liepinsh & Wüthrich, *Science* 1991;254:974–980
([doi:10.1126/science.1948083](https://doi.org/10.1126/science.1948083)),
interior-water residence times run **10⁻² to 10⁻⁸ s** while ordered *surface*
waters turn over sub-nanosecond — so **enclosure, not crystallographic order, is
the discriminator**, and C1 at 0% SASA is the interior case. **[FT via PMC]**

### But naive restoration is not safe either

Ben-Shalom et al., **JCTC 2020;16(12):7883–7894,
[doi:10.1021/acs.jctc.0c00785](https://doi.org/10.1021/acs.jctc.0c00785)**,
ran 9 edges with crystal waters retained (method 4) and removed (method 3) under
pure MD. **[FT]** Retaining them did not improve accuracy — *"neither appears to
be significantly more accurate than the other"* — but raised mean hysteresis
**7-fold, 0.51 → 3.71 kcal/mol**, because *"method 4 places different
crystallographic waters for the two ligands, so the forward perturbation
provides rather different results from the backward one."* Per-edge |M4 − M3|
reaches **17.4 kcal/mol**.

Their warning belongs in our QC design too: *"low hysteresis does not imply good
agreement with experiment… the W1–W2 perturbation with method 3 has zero
hysteresis but deviates from the experimental value by 6.7 kcal/mol"* — both end
states were dry, so there was nothing to be inconsistent about.

**The condition this sets for option 1 is the whole decision: one water set,
placed identically in both end states of every edge.** Per-ligand restoration
from different PDB entries is Ben-Shalom's method 4.

### Blind-challenge precedent: there is none

Across SAMPL4–9, D3R GC2015–GC4, CELPP and CSAR, **no instruction document tells
participants whether to add, restore or strip waters, and none requires
reporting it.** D3R: *"nor did we provide a 'prepared' receptor (e.g., with
hydrogens or with information about specific water molecules)."* **[FT]** CSAR
2010 explicitly invites it: waters *"included in a .pdb formatted file for
others to add back in if they so choose."* **[2°]**

Two retrospectives found water treatment decided the outcome, both unplanned.
D3R GC2015 HSP90: *"predictions for ligand HSP90_175 that used a closed
conformation and included the water molecule had the best results."* **[FT]**
SAMPL7 PHIP2 is the closer cautionary tale: *"SID 75, kept all structural waters
in their protocol, which made impossible the correct prediction of
water-displacing fragments such as F584."* **[FT]**

### The conserved/displaced distinction: real, but assembled rather than stated

No paper says "conserved waters cancel" and backs it with a number — do not cite
that. What the literature does support is the gap between two bodies of numbers:

| regime | source | magnitude |
|---|---|---|
| strip all waters, generic congeneric edges | Behera 2025, n=80, our stack | **~0.5 kcal/mol AUE** |
| edges where one ligand displaces a buried water | Michel 2009 (3 edges), Ben-Shalom 2020 (9) | **2–20 kcal/mol, sign inversions, 7× hysteresis** |

An order of magnitude or more, and the mechanism is Michel's: the error from
trapping equals the binding free energy of the water that should have left
(5.5, 4.2, 6.9 kcal/mol for his three). A water that stays put in both end
states contributes nothing to that.

### Unclosed gaps, kept here rather than smoothed over

Wang et al. 2015 (FEP+ benchmark) water treatment: **unknown**, paywalled —
which also leaves Gapsys 2020's inherited setup partly unexplained. Ross et al.
2020 JCTC's own with/without-GCMC RMSE table: not obtained. Wahl & Smieško 2019
per-edge values: second-hand only. JAWS's pre-FEP rule: second-hand. And **the
DENV-2 protease was deliberately out of scope for this search** — §§1–4 of this
file are our own measurement on it, not literature.

*Article metadata and the full texts of Behera et al. 2025 and Ge et al. 2022
were retrieved from PubMed/PMC.*

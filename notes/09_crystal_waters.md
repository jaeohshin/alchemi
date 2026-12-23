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

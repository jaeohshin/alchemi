# Alchemistry 2027 — Cycle-Closed Perturbation Network & `pmx` Hybrid Topology Verification

Covers `scripts/08a`–`08e`. All artifacts live in `outputs/network/`.

---

## 1. The set is a clean `(L, X, R)` congeneric lattice

`08a_decompose_rgroups.py` decomposes all 55 species onto the 16-atom planar scaffold used
for pose generation in `07a` (2-aminobenzimidazole-5-carboxamide), cutting three bonds:

| axis | bond cut | meaning | distinct groups |
|---|---|---|---|
| `L` | exocyclic 2-amino `N` → substituent | cationic amine arm | **12** |
| `X` | benzo-ring halogen | core 6-substituent | **3** (`Cl` 52, `F` 2, `H` 1) |
| `R` | amide `C(=O)` → `N(H)` | anilide / isoindoline head | **26** |

Fragment formal charges reconstruct every species' net charge exactly (asserted in the
script), confirming the decomposition is chemically faithful rather than a string trick.

Two decomposition subtleties worth recording:

- `FragmentOnBonds` tags dummies with the severed atom index as an **isotope**, which makes
  chemically identical R-groups compare as different strings. Clearing the isotope collapsed
  an apparent 38 R-groups → the true **26**, and 27 L-arms → **12**.
- The benzimidazole `N-H` tautomer admits **two equivalent core matches**, so the halogen is
  not reliably on the `c:14` position of the match. `X` is therefore detected by scanning the
  whole fused benzo ring. Without this, `A_040` was falsely reported as having no core halogen.

**`A_005` genuinely carries no core halogen** (`X = H`), consistent with the EDA flag that its
core $\text{p}K_a$ needs separate confirmation. Its clean partner is `A_029` (identical `L` and
`R`, `X`: `H → Cl`).

---

## 2. Network design (`08b_design_network.py`)

Edges are chosen as **single-dimension lattice moves** wherever possible and scored with a
LOMAP-style function (no `lomap2` in the environment, so it is implemented directly on RDKit
`rdFMCS`):

$$\text{score} = e^{-\beta\,N_{\text{dummy}}} \times f_{\text{charge}} \times f_{\text{lattice}} \times f_{\text{ring}} \times f_{\text{ringsize}}$$

with $\beta = 0.1$, $f_{\text{charge}} = 0.4$ for $|\Delta q| = 1$, and $f_{\text{lattice}} = 0.55$
for two-dimension moves. 1,027 of the 1,485 possible pairs are admissible.

### Hard rules

1. Lattice distance $\le 2$ — never perturb `L`, `X` and `R` at once.
2. $|\Delta q| \le 1$; $\Delta q = 1$ edges are charge bridges requiring a `pmx` co-alchemical ion.
3. **Direct stereo-inversion edges are forbidden.** An $R/S$ swap is not sampled by a
   dummy-atom morph. Every chiral species instead routes through an achiral hub, which the
   decomposition confirmed exists as an exact **pure-`L`** move in all five cases:

   | chiral pair | achiral hub | move |
   |---|---|---|
   | `A_001` / `A_010` | `A_014` | 1-Me-pyrrolidin-3-yl → 1-Me-azetidin-3-yl |
   | `A_017` / `A_038` | `A_019` | 1-Me-pyrrolidin-3-yl → 1-Me-azetidin-3-yl |
   | `A_022_R` / `A_022_S` | `A_031` | pyrrolidin-3-yl → azetidin-3-yl |
   | `A_041_R` / `A_041_S` | `A_054` | pyrrolidin-3-yl → azetidin-3-yl |
   | `A_053_R` / `A_053_S` | `A_027` | pyrrolidin-3-yl → azetidin-3-yl |

   These hub edges are **seeded before** the spanning tree, because they are chemically
   load-bearing and would otherwise lose out to higher-scoring competitors (they did, on the
   first run: `A_001`/`A_010` initially missed `A_014`).

4. Every edge must lie on a cycle, and on a **short** one — see §3.

### Assembly

Per charge island: seed mandatory hub edges → maximum spanning tree → eliminate every graph
bridge (so no edge is acyclic) → raise nodes toward degree 3 → trim. Then the islands are tied
together by the charge bridges.

Three refinements mattered:

- **Degree padding is one node at a time.** Adding an edge whenever *either* endpoint was
  deficient overshot to 116 edges by repeatedly attaching to already-saturated hubs. Taking the
  most deficient node and pairing it with the partner that itself most needs degree fixed this.
- **Degree 3 is a preference, not a requirement** (`PAD_SCORE_FLOOR = 0.25`). `A_026`, `A_040`,
  `A_053_R` and `A_053_S` have only two chemically clean partners; padding them to degree 3 cost
  13-heavy-atom two-dimension morphs that would have been pure noise. They stay at degree 2, on
  tight cycles. **Cycle closure is the hard constraint; degree 3 is the nice-to-have.**
- **Padding is distance-aware.** Adding edge $(u,v)$ creates a cycle of length $d(u,v)+1$, so
  partners are ranked by (partner degree, graph distance, score). This raised triangles from
  71 → 79.

---

## 3. Topology QC — all gates pass

`outputs/network/network_report.md`. **55 nodes, 108 edges, 54 independent cycles.**

| check | result |
|---|---|
| single connected component | PASS |
| every node degree $\ge 2$ | PASS (4 nodes at exactly 2, by design) |
| every edge lies on a cycle (no graph bridges) | PASS |
| **every edge sits on a cycle of length $\le 6$** | PASS |
| $\ge 4$ independent charge bridges | PASS |
| charge bridges validated by cross-island cycles | PASS (3 cycles span both islands) |
| every chiral species routes through its achiral hub | PASS |
| no direct stereo-inversion edges | PASS |
| all 50 challenge compounds present | PASS |

The decisive metric is the **tightest cycle through each edge**, not the cycle basis. The basis
contained cycles of length 17–20, which looked alarming but is an artifact of the particular
basis chosen; per-edge, the distribution is `{3: 79, 4: 22, 5: 5, 6: 2}`. A long-only cycle
cannot localise error, so `A_026__A_052` (tightest cycle 7, 10 perturbed heavy atoms) was
trimmed — it was the worst of both worlds, buying little validation while costing a full
switching run in each force field.

### Edge composition

- **93 of 108 are single-dimension moves** (`R` 55, `L` 35, `X` 3); 12 are two-dimension.
- 4 charge bridges, 2 of which perturb **zero** heavy atoms:

| bridge | type | perturbed heavy |
|---|---|---|
| `A_052 → A_052_q2` | pure protonation | **0** |
| `A_027_q1 → A_027` | pure protonation | **0** |
| `A_033 → A_048` | deprotonation + N-alkylation | 3 |
| `A_018 → A_035` | deprotonation + N-alkylation | 5 |

The two pure-protonation bridges are the gold standard: identical heavy-atom skeletons, so the
only alchemical change is the proton plus the co-alchemical counter-ion.

> **Caveat to carry into analysis.** The 10 ns pilot MD (note 04) showed the `A_027` **+1**
> state is *not* pose-stable — it loses `N1···A:ASP81.O` and drifts to `4.44 ± 0.23 Å`. So the
> `A_027_q1 → A_027` bridge has a questionable complex-leg end state. It is deliberately **not
> load-bearing**: three other independent bridges carry the islands, and the `A_052 ↔ A_052_q2`
> bridge (the genuinely borderline $\text{p}K_a$ compound) is the one to trust. If cycle closure
> across the charge boundary is poor, suspect `A_027_q1` first.

---

## 4. `pmx` hybrid topology verification (`08c_build_hybrids.py`)

`pmx atomMapping` → `pmx ligandHybrid` for **108 edges × 2 force fields = 216 hybrids**, built
in 38 s on 14 workers.

**216/216 OK. Cross-FF mapping agreement: 108/108.**

Exit codes are not trusted on their own; each hybrid is parsed and checked for:

- both end states carrying the correct **integer** net charge — this is what would catch a
  silently mis-mapped charge bridge. Verified e.g. `A_052__A_052_q2`: $q_A = +1.000$,
  $q_B = +2.000$ exactly.
- mapped-atom count consistent with the MCS size predicted in `08b`,
- non-degenerate dummy regions.

Identical `n_pairs` and `n_atoms` across `gaff2` and `openff230` confirms the two topologies are
atom-ordered consistently, so the edges are comparable across force fields — a prerequisite for
the planned two-FF consensus average.

### The hub edges are the expensive ones

The worst-mapping edges are precisely the **mandatory achiral-hub edges**: 33–34 dummy atoms for
only 8–9 heavy-atom changes (`A_001__A_014`, `A_017__A_019`, `A_035__A_053_R`, …). `pmx` is not
mapping the ring atoms onto each other — it decouples the whole ring on both sides.

This was tested, not assumed: `--dMCS`, `--d 0.15`, `--no-mcs` and `--RingsOnly` were all
compared against the default on three hub edges. **None improved on the default**, and `--dMCS`
/ `--no-mcs` / `--RingsOnly` made `A_035__A_053_R` worse (0.382 → 0.439). The cost is intrinsic:
a 5-ring genuinely cannot map atom-for-atom onto a 4-ring. The response is more sampling, not
better mapping.

---

## 5. Production plan (`08d_production_plan.py`)

Rather than run every edge at the cost of the worst one, each edge gets a sampling tier:

| tier | criterion | switches | equil | edges | h/FF |
|---|---|---|---|---|---|
| **A** standard | clean morph ($\le 20$ dummies, map score $< 0.30$) | 80 × 50 ps | 6 ns | 57 | 100 |
| **B** extended | moderate (> 20 dummies or score $\ge 0.30$) | 100 × 100 ps | 6 ns | 28 | 90 |
| **C** heavy | > 28 dummies, score $\ge 0.38$, **or any charge bridge** | 120 × 200 ps | 12 ns | 23 | 150 |

**Total: 339 h/FF ≈ 14.1 days; both force fields ≈ 28.2 days** on the RTX 4090.

A flat tier-A network would be 189 h/FF but would under-sample 51 edges. The 23 tier-C edges
(4 charge bridges + 19 ring contractions) should be run and inspected **first** — they are where
cycle closure will fail if anything does.

---

## 6. Files

```text
outputs/network/
├── rgroups_55.csv         (L, X, R) lattice coordinate per species
├── candidates.csv         all 1,027 scored admissible pairs (audit trail)
├── edges.csv              the 108 production edges
├── network_report.md      topology QC gates, cycle & degree statistics
├── hybrid_qc.csv          216 rows: per (edge, FF) charge/dummy/mapping verification
├── hybrids/<edge>/<ff>/   pairs1.dat, merged.itp, mergedA/B.pdb, ffmerged.itp
├── production_plan.csv    per-edge sampling tier for the 09 run scripts
└── network.png / .svg     figure for the method report
```

---

## 7. Next

1. Pilot `pmx` non-equilibrium switching on a tier-A edge (e.g. `A_023__A_050`, pure `X`) and a
   tier-C charge bridge (`A_052__A_052_q2`) — validate forward/reverse work overlap, Crooks
   convergence and the co-alchemical ion setup before committing GPU-weeks.
2. Execute the production map, tier-C edges first.
3. `kJ/mol → kcal/mol` ($/\,4.184$) → `cinnabar` MLE node $\Delta G \pm \sigma$ → Boltzmann
   racemate synthesis → two-FF consensus. Submit before **2027-01-15**.

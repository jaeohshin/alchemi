# Analysis plan — the choices that must be fixed before the numbers arrive

**Draft of 2026-12-23. Not yet agreed.** Every item below is marked either
*settled* (with the measurement or citation that settles it) or **OPEN**, which
means it needs a decision from the person running this project. Nothing here is
implemented yet.

Mey et al. §4.1 is explicit that the analysis choice has to be registered in
advance, because deciding it after seeing the numbers is the specific thing a
blind challenge punishes. That is the only reason this file exists before the
numbers do.

---

## 1. What the challenge actually wants

From `notes/03`, the official schema:

| file | rows | columns |
|---|---|---|
| per-compound prediction | **exactly 50**, no NaN/inf | `Molecule_Name`, `CXSMILES`, `denv2_ns2b_ns3_potency_predicted`, `..._uncertainty` |
| perturbation network | one per edge | `Molecule_Name_A`, `Molecule_Name_B`, `..._ddg`, `..._ddg_uncertainty` |

All in kcal/mol. Primary metric **Kendall's τ**; relative submissions are
mean-centred before final scoring, so the additive constant the MLE cannot
determine does not matter. Live board scores a 24/50 subset, the intermediate
and final boards all 50. Submission cooldown **48 h**, so the pipeline has to
be working several days before 2027-01-15, not on the day.

## 2. The chain that does not exist yet

```
108 edges x 2 force fields x 3 replicates
        |  (a) per-edge, across replicates          -> 09j, written
        |  (b) across the two force fields          -> OPEN, nothing written
        |  (c) edges -> per-species dG (MLE)        -> nothing written
        |  (d) 55 species -> 50 molecules           -> nothing written
        v
   50 rows + 108 rows
```

`cinnabar` 0.6.1 is installed and has never been imported by anything in this
repo. Steps (b), (c) and (d) are the whole remaining deliverable.

## 3. The network, measured

Checked against `outputs/network/edges.csv` on 2026-12-23:

- 108 edges over **55 species**, a **single connected component**
- degree: min 2, median 3, max 10 — **no leaf nodes**
- 54 edges would span it, so there are **54 independent cycles** of redundancy
- 4 charge bridges: `A_027_q1__A_027`, `A_052__A_052_q2`, `A_033__A_048`,
  `A_018__A_035`

Two consequences. The MLE has real redundancy to exploit, which is the whole
argument for using one. And **dropping an edge can disconnect the graph**: at
minimum degree 2, losing both edges at one node orphans it, and an orphaned node
has no predicted ΔG at all, which the submission forbids (50 rows, no NaN). The
exclusion rule in §5 therefore has to be checked against connectivity, not just
applied.

## 4. Settled already, and on what

- **Estimator: BAR.** *Settled, on a measurement.* The work distributions are
  not Gaussian — KS rejects on 0/2 directions for the bridge complex leg and
  1/2 for its water leg — so CGI and Jarzynski-Gaussian must not be quoted.
  BAR assumes only the Crooks relation. `JARZ_Gauss` sat 48 kJ/mol away from
  BAR on that edge, which is what assuming what the data rejects costs.
- **Per-edge error: `max(replicate SEM, bootstrap/sqrt(n))`.** *Settled, on a
  measurement.* `09j`; see `notes/06` Principle 7 for the test that replaced
  the old scatter check (which had 36.7 % power against a true 2x
  understatement).
- **Per-leg BAR error: the larger of bootstrap and analytical.** *Settled.*
  The analytical one was larger on every leg measured here, and Baumann et al.
  read it as the phase-space-overlap flag.
- **Cycle closure read against its own σ, not 1 kcal/mol.** *Settled, on a
  measurement.* A fixed 1 kcal/mol tolerance had a 30.7 % false-positive rate
  at a per-edge error of 0.564 kcal/mol.

## 5. OPEN — decisions needed

### (b) How to combine GAFF2 and OpenFF-2.3.0

Three defensible options, and they are not equivalent:

| option | argument for | argument against |
|---|---|---|
| **average the two ΔΔG per edge** | Gapsys et al. 2020 average precisely because the two force fields disagree, and the average beat both on 482 perturbations | halves the effective replicate count per force field for a fixed budget |
| **pick one, report the other as a check** | a single self-consistent model; no implicit claim that errors are independent | throws away half the compute |
| **submit both, pick by live-board τ** | maximises the score | **this is fitting to the 24-compound live subset**, and the cooldown makes it slow; it is also the thing Mey §4.1 warns against |

The third is a scoring strategy, not an analysis choice, and registering it in
advance does not make it less of one. Recommendation: **average**, with the
per-edge spread between force fields reported as a systematic term beside the
statistical error — but this is the user's call and it changes the compute plan,
because averaging only pays if both force fields are run on every edge.

### (c) Edges to per-species ΔG

- **`cinnabar`/DiffNet MLE** (Xu 2019) versus a plain spanning tree. The MLE
  uses all 54 redundant cycles and propagates a covariance; the spanning tree
  throws them away. Recommendation: **MLE**, and this one is close to settled —
  the redundancy measured in §3 is exactly what it is for.
- **Uncertainty**: the MLE covariance diagonal, or a bootstrap over edges.
  **OPEN.** The covariance assumes the per-edge errors are right, and §4's
  per-edge error is itself a `max()` of two estimators. A bootstrap over edges
  would not assume that. Unresolved and worth measuring before choosing.
- **No experimental anchor exists** (that is the point of a blind challenge),
  so ΔG comes out only up to an additive constant. Harmless: scoring
  mean-centres. The `uncertainty` column must then describe the *relative*
  precision, and we should say so in the method disclosure rather than let a
  reader assume absolute accuracy.

### (d) 55 species -> 50 molecules

Five molecules carry more than one species, and **the two kinds are not the same
problem**:

| molecule | species | kind |
|---|---|---|
| `A_022` | `A_022_R`, `A_022_S` | racemate |
| `A_041` | `A_041_R`, `A_041_S` | racemate |
| `A_053` | `A_053_R`, `A_053_S` | racemate |
| `A_027` | `A_027`, `A_027_q1` | protonation microstates |
| `A_052` | `A_052`, `A_052_q2` | protonation microstates |

**Racemates.** For a 1:1 mixture assayed as one compound, each enantiomer is at
half the total concentration, so at low occupancy
`C_tot/K_app = (C_tot/2)(1/K_R + 1/K_S)`, i.e. the *association* constants
average:

```
dG_app = -RT ln[ ( exp(-dG_R/RT) + exp(-dG_S/RT) ) / 2 ]
```

This is settled arithmetic, not a choice — the only decision is whether to
propagate the two errors through it analytically or by sampling.

**Protonation microstates.** The same form, but **the weights are not equal**:

```
dG_app = -RT ln[ sum_i f_i exp(-dG_i/RT) ],   f_i from pKa and pH 7.5
```

and `f_i` is an input this project does not have. `notes/01` carries literature
*ranges*, not computed values:

| molecule | pKa estimate | fraction of the protonated state at pH 7.5 |
|---|---|---|
| `A_027` (and `A_035`, `A_048`, `A_053`) | 8.5–9.3 | >0.9 — **the minor state barely matters** |
| `A_052` | **6.8–7.5** | **0.17–0.50** — a factor of three, undetermined |

So `A_027` can be handled by taking the dominant microstate and losing almost
nothing, while **`A_052` cannot**: across the quoted pKa range the weight moves
by a factor of three, which is up to ~0.6 kcal/mol of shift on that one
compound. Options, all **OPEN**:

1. take the dominant microstate everywhere and say so (wrong for `A_052`, but
   wrong by a bounded and stateable amount on 1 of 50 compounds);
2. assume equal populations for `A_052` (an arbitrary weight dressed as a
   calculation);
3. get a pKa prediction for `A_052` from a tool built for it, and register the
   tool and version before using the number.

Option 3 is the only one that is not a guess, and it costs no GPU time. It does
introduce an external dependency into the method disclosure, which has to be
declared under `protonation`.

Note that this is also the measurement that justifies the two protonation
bridges existing at all: if the minor state is at 10 % it contributes
~0.06 kcal/mol, and the bridge edge is then a consistency check rather than a
component of the answer.

## 6. What still has no plan at all

- **Exclusion rule.** Which edges are dropped, decided *before* seeing which
  ones fail, and checked against the connectivity in §3. Nothing written.
- **Method disclosure fields.** `pose_prediction`, `protonation`,
  `protein_prep`, `forcefields`, `alchemical_engine`, `topology`, `sampling`
  are mandatory for a relative submission. Every one of them is answerable from
  this repo today, but none is written down in the form the submission wants.
- **The `CXSMILES` column.** Must match the challenge's own strings exactly; we
  should copy theirs rather than regenerate, and check all 50 match before the
  first submission rather than at the deadline.
- **A dry run of the whole chain on fake ΔΔG**, to prove the 50 rows come out
  well-formed before any real number depends on it.

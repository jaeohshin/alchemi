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

From `notes/02_challenge_and_network.md`, the official schema:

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
  measurement.* `09j`; see `notes/03_protocol_and_principles.md` Principle 7 for the test that replaced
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
- ~~**Uncertainty**: the MLE covariance diagonal, or a bootstrap over edges.~~
  **Settled 2026-12-23, on a measurement: the covariance diagonal.** Over 40
  synthetic campaigns on the real topology, cinnabar's reported per-species
  uncertainty tracks the true RMS error closely — 0.262 against 0.273 at our
  measured errors, 0.431 against 0.437 when the bridges are three times worse.
  It is neither optimistic nor conservative at the precision we work at, so
  there is nothing for a bootstrap to fix. This is conditional on the per-edge
  errors being right, which §4 addresses separately.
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

and `f_i` is an input this project does not have. `notes/01_system_and_setup.md` carries literature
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

## 5b. What the dry run found, and one measurement it made possible

`09p_assemble_submission.py` was written with a `--synthetic` mode that invents
self-consistent ΔΔG from a planted per-species ΔG, so the chain can be exercised
before any real number depends on it. It paid for itself immediately.

**The 50 molecules are exactly the official 50.** Checked against
`data/raw/alchemistry-2027-challenge_TEST_BLINDED.csv`: no compound in the
official set is uncovered by our network and none of ours is outside it. The
`CXSMILES` strings are copied from that file rather than regenerated, so the
column cannot drift.

**Species edges do not map one-to-one onto molecule pairs.** 108 species edges
are 2 within-molecule edges (`A_027_q1__A_027`, `A_052__A_052_q2`) plus **99
distinct molecule pairs**, 7 of which carry two species edges each. Every one of
those 7 involves a racemate: R and S each have their own edge to the partner.
The submission rejects a duplicated pair, so the collapse rule is a third open
choice the plan had not noticed — now `--network-ddg {measured, from-mle}`,
with no default.

**Nine species edges land on a microstate that `dominant` discards.** Six sit on
`A_027_q1` (to `A_029`, `A_034`, `A_054`, `A_031`, `A_051`, and the bridge) and
three on `A_052_q2` (to `A_048`, `A_035`, `A_027`). Quoting those under the
molecule's name reports a ΔΔG to a state the prediction file has weighted to
zero; on synthetic data that disagreed with the molecule-level value by up to
**2.6 kcal/mol**. They are not wasted — the MLE uses them to place the
microstate and the charge bridge carries that to the state we keep — but they
are not a molecule-level measurement, and `measured` now says so instead of
averaging them in.

### The 4 charge bridges carry the whole +1/+2 offset

From the edge table's own charge columns: **49 species at +1, 6 at +2, joined by
exactly 4 edges** — `A_027_q1__A_027`, `A_052__A_052_q2`, `A_033__A_048`,
`A_018__A_035`. The relative placement of those 6 species, which are 4 to 5 of
the 50 compounds and include the crystal ligand `A_027`, rests on nothing else.
That sounds like the most important precision in the campaign. **It is measured,
and it is not.**

40 synthetic campaigns per row on the real topology, planted ΔG, per-edge errors
set separately for the bridges:

| σ ordinary | σ bridge | offset RMS error | per-species RMS |
|---|---|---|---|
| 0.17 | 0.17 | 0.162 | 0.137 |
| 0.17 | **0.47** (measured) | **0.273** | **0.145** |
| 0.17 | 0.90 | 0.437 | 0.180 |
| 0.30 | 0.47 | 0.298 | 0.240 |

The 4 bridges in parallel behave like a single edge of error σ/2, so bridge
error passes almost undamped into the cluster offset — but the per-species RMS
barely moves, because the offset shifts 5 compounds as a block and leaves the
other 45 in order.

Scored the way the challenge scores, 80 campaigns per row, 55 species combined
down to 50 molecules and ranked by Kendall's τ:

| σ ordinary | σ bridge | τ (spread 1.5) | τ (spread 0.8) |
|---|---|---|---|
| 0.12 | 0.47 | **0.955** | **0.917** |
| 0.17 | 0.17 | 0.943 | 0.891 |
| 0.17 | 0.25 | 0.946 | 0.897 |
| 0.17 | **0.47** (where we are) | **0.938** | **0.885** |
| 0.17 | 0.90 | 0.927 | 0.865 |
| 0.25 | 0.47 | 0.913 | 0.839 |
| 0.30 | 0.47 | 0.899 | 0.816 |

SEM is 0.002–0.004, so the 0.25-row reading a touch above the 0.17-row is noise,
not a real effect.

Read down the column. **Perfecting all four bridges — 0.47 to 0.17 — buys
+0.005 τ. Improving the 104 ordinary edges from 0.17 to 0.12 buys +0.017, three
times as much, and letting them slip to 0.30 costs −0.039.** The ordering holds
at both planted spreads. Per edge the bridges are individually worth more, but
there are only four of them, and the total gain available from them is small.
This bears directly on the 916 GPU-h still unallocated, and it points the
opposite way to the intuition that the bridges are where precision matters
because they are the only link between the clusters.

Three caveats, because this result will be quoted:

1. The planted ΔG are i.i.d. normal. A real potency distribution with ties or
   clusters changes how sensitive τ is to a given error.
2. Per-edge errors are drawn independent and Gaussian. The real ones are
   correlated through shared end states, and `notes/03_protocol_and_principles.md` records that BAR's
   bootstrap is *conservative* in our regime rather than optimistic.
3. **This measures the analysis contribution only.** τ here is against a planted
   computational truth, so it says nothing whatever about force-field error,
   which is what will actually dominate τ against experiment. It bounds what
   better sampling can buy, not what the answer will be worth.

## 5c. The A_050 equilibration hypothesis — registered 2026-12-23, before the test ran

Running 09m over all four finished edges turned up a pattern sharper than the
open question it was meant to answer. The gate's question 1 is phrased about
**switch length**. The data say **equilibration**, and not everywhere — in one
place:

| edge | state B | complex **rev** drift (kJ/mol) | σ | flagged |
|---|---|---|---|---|
| `A_002__A_020` | A_020 | +0.83 | 0.28 | clean |
| `A_018__A_035` | A_035 | +1.87 | 0.22 | clean |
| `A_002__A_050` | **A_050** | −5.11 | 2.07 | yes |
| `A_020__A_050` | **A_050** | −10.79 | 4.16 | yes |

Never the water leg. Never the forward direction. Only the complex leg, only
the reverse direction — which samples the **state-B** equilibrium — and only on
the two edges whose state B is **A_050**. On `A_020__A_050` three independent
diagnostics agree: the drift (4.16σ), the halves test (4.3σ), and the discard
scan (dG moves 4.79 kJ/mol, 2.1σ, when leading transitions are dropped).

**Hypothesis.** A_050's *bound* end state has not converged in 5 ns of
equilibration. This is a property of that ligand, not of the protocol. A_050
touches **4 of 108 edges**, so if it is right the remedy is four edges, not a
network-wide increase in equil_ns.

**The test, and why it needs three runs rather than one.** `A_020__A_050`,
gaff2, at replicates the campaign can never queue (`configs/work_split.json`
reserves 4–9 for exactly this):

| run | complex equil_ns | role |
|---|---|---|
| r4 | 5 (unchanged) | **control** — a different seed at the SAME setting |
| r5 | 15 | treatment |
| r6 | 15 | treatment, second seed |

The control is the part that makes this an experiment. A single longer run
coming back clean would prove nothing, because nobody has yet measured how much
this drift statistic varies between replicates at a fixed setting. r4 measures
that; r5 and r6 are judged against it, not against zero.

**Registered predictions, in order of how much they would decide:**

1. **Primary.** If equilibration is the cause, r5 and r6 show |drift| below the
   flag floor (5.2 kJ/mol) and below 2σ, while r4 still flags. If the switch is
   too fast instead, r5 and r6 keep drifting at roughly the r1 magnitude —
   longer equilibration does not reduce the dissipation of a too-fast switch.
2. **Secondary.** The halves test on r5/r6 falls below 2σ (r1: 4.3σ).
3. **Secondary.** The discard scan moves dG less than r1's 4.79 kJ/mol.
4. **Weak, and stated because it is risky.** ΔΔG moves *toward* the value that
   closes the triangle. r1 measured +2.691 ± 0.552 against a closure
   requirement of +1.917 ± 0.372. This is weak because closure depends on two
   other edges as well, and because changing equil_ns changes the trajectory,
   so ΔΔG moves somewhat from replicate noise alone — the concurrent
   `A_002__A_020` replicate series is what sets the scale for "somewhat".

**What this test cannot settle.** 15 ns is a probe, not a proposed parameter.
Finding that 15 fixes it does not say 15 is right, or that 10 would not do, or
what the other three A_050 edges need. Choosing a production value needs more
than one edge, which is a standing rule in this project and is the user's call,
not this file's.

**An independent check, run before the GPU test, that did NOT support the
hypothesis.** `eq1.edr` survives tidying, so state B's equilibration can be
examined directly, in the one coordinate where a ligand's relaxation should
show: `dVremain/dl`, which is dominated by the perturbed region where total
potential energy is dominated by 50,000 atoms of solvent. Slope over the second
half only (the first half is the approach to equilibrium by construction):

| edge | state A (`eq0`) | **state B (`eq1`)** | 09m work-drift verdict |
|---|---|---|---|
| `A_002__A_020` | +7.33 | −2.81 | clean |
| `A_018__A_035` | +0.58 | **+11.45** | clean |
| `A_002__A_050` | −6.85 | −4.25 | flagged |
| `A_020__A_050` | +3.31 | +5.71 | flagged |

kJ/mol per ns. **The A_050 edges are not singled out.** The largest state-B
drift of all eight is on `A_018__A_035`, which 09m calls clean, and the more
weakly flagged A_050 edge has one of the smallest. `dV/dl` has thousands of
points against the work test's 80 transitions, so it is the more sensitive
probe, and its silence here is informative rather than merely absent.

This is **non-corroboration, not refutation**, and the difference matters. The
two tests measure different things: during equilibration lambda is fixed at an
end state, so `dV/dl` is the instantaneous alchemical gradient, not the quantity
the switches integrate. A non-stationary ensemble could in principle show in one
and not the other. But the hypothesis predicted a visible A_050 signature in any
reasonable probe of state B's convergence, and this probe does not show one, so
the hypothesis is weaker than the work-drift table alone made it look. Recorded
here **before** r4/r5/r6 land, so that the registered prediction is judged
against everything that was known beforehand and not only against the evidence
that pointed the convenient way.

**A separate thing this turned up, not part of the hypothesis.**
`A_018__A_035` -- the charge bridge -- has the largest state-B `dV/dl` drift in
the set, +11.45 kJ/mol/ns, which over the second half is a change of order 4% of
its mean. Its work values are clean, so nothing is obviously wrong with the
edge, and gate question 2 (bridge *water* equilibration) resolved ok -- this is
the *complex* leg, a different question that nobody has asked. It is not acted
on here and it is not folded into the A_050 case; it is written down so it is
not lost.

**What would refute the ligand-specific reading.** Any edge whose state B is not
A_050 showing the same complex-rev drift. The six triangle-2 and triangle-3
edges now running contain no A_050, so they are a genuine out-of-sample check on
the "clean elsewhere" half of the claim — if one of them drifts in the complex
reverse leg, the hypothesis as stated is wrong.

## 6. What still has no plan at all

- **Exclusion rule.** Which edges are dropped, decided *before* seeing which
  ones fail, and checked against the connectivity in §3. Nothing written.
- **Method disclosure fields.** `pose_prediction`, `protonation`,
  `protein_prep`, `forcefields`, `alchemical_engine`, `topology`, `sampling`
  are mandatory for a relative submission. Every one of them is answerable from
  this repo today, but none is written down in the form the submission wants.
- ~~The `CXSMILES` column~~ — **closed 2026-12-23**: copied verbatim from the challenge file and asserted on every write; our 50 molecules are exactly the official 50 (§5b). Previously: Must match the challenge's own strings exactly; we
  should copy theirs rather than regenerate, and check all 50 match before the
  first submission rather than at the deadline.
- ~~A dry run of the whole chain on fake ΔΔG~~ — **done 2026-12-23**,
  `09p --synthetic`; see §5b for what it found. It writes 50 well-formed rows
  and 99 network rows, and refuses to write anything when validation fails.
- **A third open choice the dry run created**: `--network-ddg
  {measured, from-mle}`, §5b. Not decided.

---

## 5d. State-B minimisation — registered 2026-12-23, before the runs land

**The defect.** `configs/em.mdp` has no free-energy section, so the single
minimisation 09a runs evaluates **state A only**. Every atom that is a dummy in
A but real in B keeps the geometry the hybrid-topology build gave it, relaxed
against an interaction that is switched off. `eq1` is then handed that
structure and asked to start state B from it. Read straight out of the runs'
own output: `em.log: free-energy = no`, `eq1.log: free-energy = yes,
init-lambda = 1`.

**What it costs today.** `A_029__A_033` and `A_005__A_033` die outright —
state A runs its full 6 ns, state B dies at step 0 (T = 1.9e6 K, *pressure
scaling more than 1%, mu: 32356.9*). And the protocol cannot see it coming: the
state-A Fmax is **472.36** on the edge that dies against **472.58** on
`A_005__A_029`, which runs fine. Nothing we compute distinguishes them.

**The change under test.** `09a --minimise-end-states` (default **off**,
commit `026133b`) runs a second minimisation at λ=1 with the soft-core settings
copied from `pmx_eq.mdp`, and writes `em1.gro` beside `em.gro`. `em.gro` is
untouched, so state A starts exactly where it always did; 09b starts eq1 from
`em1.gro` when the file exists and from `em.gro` when it does not, so the 11
finished runs and every in-flight resume are unaffected.

Verified on the committed code path before any GPU time was spent
(`buildcmp/bstate25`, CPU only): converges to Fmax < 500 in **913 steps**,
Epot −6.6009e5, and state B then completes step 0 at **T = 296.3 K** with
**0** occurrences of *Constraint error in algorithm*, against 1 from the
A-minimised structure.

**The runs** — SLURM array `502721`, all gaff2, all on exempt replicates so
nothing can collide with the campaign:

| run | replicates | what it tests |
|---|---|---|
| `A_002__A_020` | 8, 9 | harmlessness on a clean edge |
| `A_020__A_050` | 7, 8 | whether it removes the complex-reverse drift |
| `A_029__A_033` | 7 | whether it fixes the edge that dies |

**Predictions, ranked, written before the numbers exist:**

1. **`A_029__A_033` r7 completes.** Strongest and least escapable: the edge
   dies at step 0 today. If this fails the diagnosis is wrong or incomplete.
2. **`A_002__A_020` r8/r9 agree with the flag-off distribution.** Six runs give
   mean −0.607, **SD 0.207**, SEM 0.093. Two new runs have SEM 0.146, so the
   difference of means carries 0.173; the prediction is **|Δ| < 0.35
   kcal/mol**. A clean edge's state B should already be near its own minimum,
   so there should be little left to relax.
3. **`A_020__A_050` r7/r8 lose the complex-reverse drift.** Measured on r1:
   **4.16σ** (and halves 4.3σ, discard scan 4.79 kJ/mol). The prediction is
   that it falls below the 2σ flag threshold, and that ΔΔG moves from the
   measured **+2.691 ± 0.552** toward the cycle-closure prediction **+1.917 ±
   0.372**.

**What this cannot settle.** Two replicates per arm. A null on (2) means *no
shift larger than about 0.35 kcal/mol*, not *no shift* — and that is the arm
that decides whether adopting the flag would force the finished runs to be
re-run. Prediction (3) is a **different mechanism** from §5c: that hypothesis
was slow state-B *equilibration*, this one is a bad state-B *starting
structure*. They are not the same claim and both can be false — the
independent `dV/dλ` check already failed to support §5c, and the largest
state-B drift in that check (`A_018__A_035`, +11.45 kJ/mol/ns) sits on a clean
edge.

**What would refute adoption even if all three predictions hold.** A shift
larger than 2σ on the harmlessness arm. That would mean the flag changes clean
edges as well as broken ones, and network-wide adoption would require
re-running all 11 finished runs rather than only the A_033 edges.

**Not adopted.** The flag is off. Whether it becomes the protocol, and whether
the finished runs are re-run, are the user's calls once these five numbers
exist.

---

## 5e. The A_050 control landed, and it broke half the hypothesis (2026-12-23)

Two defects had to be fixed before this could be measured at all, and both had
been hiding the same thing — the diagnostic inputs never reached the machine
that does the analysis:

1. **`09q` named three files to carry and copied one.** `WANTED` listed
   `edge_summary.json`, `results.txt` and `calibration.json`, but only the
   first sits at the run level; the other two are per leg, under `complex/`
   and `water/`, and the merge looked for them at `run/<name>`, which is
   nothing. They had never been copied, silently, since the script was
   written. The merge now walks the run, and `work_fwd.dat` / `work_rev.dat`
   are in `WANTED` as well — 9 KB a leg, and the only thing 09m reads.
   Runs already collected are backfilled, because a run that agrees is not in
   question and carrying what it lacks changes no number. 13 runs x 6 files.
2. **`09m --all` iterated `for rep in (1, 2, 3)`.** Every repeat run above r3
   was skipped — and the repeats are the entire point of a drift audit, since
   a drift seen twice on independent seeds is a finding and a drift seen once
   is a candidate. It now enumerates what is on disk. This alone took the
   audit from 14 runs to 19.

### The control reproduced the drift

`A_020__A_050` [gaff2] r4 — a different seed at the same setting, run at a
different site — was the arm that makes 5c an experiment:

| run | site | seed (eq1 gen) | complex **rev** drift | σ | halves |
|---|---|---|---|---|---|
| r1 | desktop | — | −10.79 kJ/mol | 4.16 | 4.3σ |
| **r4** | **syntax** | 448645228 | **−11.78 kJ/mol** | **5.10** | **4.4σ** |

Same leg, same direction, same sign, same magnitude to within 1 kJ/mol, on
independent seeds and independent hardware. **The drift is not a seed
accident.** 5c's primary prediction required exactly this of the control, and
it held. r5 and r6 (eq_ns 15.0, jobs 502394_1/2) are the treatment arm and were
still running when this was written.

### But it is not confined to A_050, and that was the other half

With every replicate on disk now audited — 19 runs, 38 complex legs, 36 water
legs, flag floor as 09m computes it, threshold 3σ:

| leg | legs | drift ≥ 3σ |
|---|---|---|
| **complex** | 38 | **6 (16%)** |
| water | 36 | 1 (3%) |

5 of 19 runs (26%) carry at least one. Ranked:

| edge | ff | rep | dir | drift (kJ/mol) | σ |
|---|---|---|---|---|---|
| `A_014__A_046` | gaff2 | r1 | rev | **+18.08** | 5.25 |
| `A_020__A_050` | gaff2 | r4 | rev | −11.78 | 5.10 |
| `A_020__A_050` | gaff2 | r1 | rev | −10.79 | 4.16 |
| `A_002__A_020` | openff230 | r1 | fwd | +10.23 | 3.53 |
| `A_002__A_020` | gaff2 | r7 | fwd | −7.86 | 3.38 |
| `A_014__A_046` | gaff2 | r1 | fwd | −8.48 | 3.34 |

5c claimed this was "a property of that ligand, not of the protocol", and that
the remedy was therefore "four edges, not a network-wide increase in equil_ns".
**That is now falsified.** `A_014__A_046` drifts harder than either A_050 run
and in *both* directions with opposite signs — the signature of both end states
relaxing. `A_002__A_020`, the edge with five replicates and the one used as the
site control, drifts in two separate runs.

Two further readings of the same table:

- **It is the complex leg, 16% against water's 3%.** A protein environment
  relaxing on a timescale 6 ns does not reach predicts exactly this asymmetry;
  nothing about switch length does.
- **It follows neither the edge nor the force field but the individual run.**
  `A_014__A_046` drifts badly in gaff2 (5.25σ) and is clean in openff230
  (0.58σ); `A_002__A_020` is the reverse — clean in gaff2 r1, 3.53σ in
  openff230 r1. So it is which basin that particular equilibration happened to
  land in, which is what more equilibration, or more replicates, addresses.

### What this does and does not decide

It does not set a number. 6 ns is under-converged for the complex leg in about
a sixth of legs; it does not follow that 15 is right, or 10, and one edge's
treatment arm cannot say. **Raising `equil_ns` is a protocol parameter change
across a cycle-closed network — Principle 1's corollary makes it a rerun of
everything already done, and it is the user's call, not this file's.**

What it does decide is that **gate question 2 was answered on too narrow a
sample**. Q2 reads `ok` — "both end states settled" — on the two charge-bridge
legs alone. The same test over 38 complex legs disagrees. Q2's verdict should
be read as scoped to the bridges until the gate audits the whole set.

---

## 5f. The overnight tests — registered 2026-12-23 19:4x, before any of them has a number

Four tests, queued as syntax slots free. Replicate numbers **r11 and up** for all
of them, so a test run is never mistaken for a campaign replicate. The user is
away; none of these changes a protocol parameter, all of them measure one.

### Test 1 — the C1 water (user approved building the option tonight)

`A_018__A_035` [gaff2], `--place-site-water C1`, r11 and r12, against the
existing r1 built without it. That edge because it has the **starkest C1 split**:
eq0 occupied 120/151 frames (79%), eq1 **0/151**, minimum approach 5.20 A.

09t's dry run already changed what we think the mechanism is. `gmx solvate`
leaves this site empty in **all three** structures checked — nearest water
5.91-5.96 A — so the 5/12 occupancy in `notes/01_system_and_setup.md` section 4 came entirely from
waters **entering during equilibration**, not from placement variance. The target
geometry is identical to two decimals across three different edges: clearance
2.86 A, H-bonds 3.06 / 2.62 / 2.61 A to Ser163 OG, Leu149 O, Ala164 O.

**Registered predictions:**

1. **Primary, and the one that decides whether the option is worth anything.**
   With the water placed, `09s` reports the site occupied in **both** end states
   for both replicates — no split. If it still empties on one side, placement is
   not enough and the remedy is enhanced sampling, not a starting structure.
2. **ddG moves less than the replicate spread.** r1 without water gave -0.586.
   The best spread estimate we have on any tier-A edge is `A_002__A_020`'s
   SD 0.207 over 6 replicates, so **|ddG(water) - (-0.586)| < 0.4 kcal/mol** is
   the prediction. A conserved water equidistant from both ligands *should*
   cancel; this is the test of whether it does.
3. **Hysteresis does not rise.** Ben-Shalom et al. 2020 saw 0.51 -> 3.71 kcal/mol
   when waters were placed inconsistently between end states. Ours are placed in
   the shared pre-equilibration structure, so this should not happen — and if it
   does, that is the finding, not a nuisance.
4. **Stated because it is risky:** the C1 water is ~7 A below the S1 floor and
   both ligands' R-groups are in S1/S2, so prediction 2 should hold *easily*. If
   it does not, the assumption that this site is equidistant from every ligand in
   the series is wrong, and rule 0's surviving ground goes with it.

### Test 2 — 200 ps switching on a tier-A edge

`A_002__A_020` [gaff2], `--switch-ps 200`, r11 and r12. **This edge because the
null already exists**: 6 replicates at 50 ps, mean -0.607, SD 0.207, SEM 0.093.
No other edge has that, which makes this the cheapest decisive test available.

Why it is needed even though gate Q1 reads `ok`: Q1 was measured on a **charge
bridge** (the 284 kJ/mol figures), not on a tier-A edge, and tier A is 57 of 108
edges. Three things point the same way — Q1, the overlap diagnostic (0/80
transitions cross dG on every complex leg examined, hysteresis 38-55 kJ/mol), and
Behera et al. 2025's own 200 ps for charge-conserving transformations — and none
of the three is a tier-A measurement.

**Registered predictions:** (a) hysteresis on the complex leg falls
substantially from its 50 ps value; (b) transitions crossing dG rises above
0/80 — this is the one that matters, because zero overlap is what makes BAR's
error bar grow fast; (c) ddG stays inside the 50 ps distribution,
**|delta| < 0.4 kcal/mol** against -0.607. (c) failing would mean 50 ps carries a
bias, which is a much larger claim than imprecision and would need its own
replication before anyone acts on it.

### Test 3 — tier B and tier C cost, from scratch

One `B_extended` and one `C_heavy` edge, fresh, r11. **This project has zero
usable cost data for either tier**: the only finished C_heavy edge reported
2.655 h, of which the complex leg was 32 s of reused work, and section 5b
records that as fiction. Until this lands, decisions B2 (January scope) and B3
(tier switch length) cannot be answered with a number.

Not a prediction but the planning figure it tests: the plan assumes
1.75 / 3.2 / 6.5 h per force field for A / B / C, i.e. tier C at 3.7x tier A.
Measured tier A on syntax is 2.63 h, so if the ratio holds, tier C should come in
near 9.8 h.

### Test 4 — does `A_014__A_046`'s drift reproduce?

`A_014__A_046` [gaff2] r11. Section 5e found 6 of 38 complex legs drifting at or
past 3 sigma, and `A_014__A_046` r1 is the **worst of all** — 5.25 sigma reverse,
3.34 sigma forward, opposite signs, JARZ top term 98%. `A_020__A_050` earned its
place by reproducing on an independent seed at a different site; this one has a
single run.

**Registered prediction:** if the drift is a property of the equilibration rather
than of that one trajectory, r11 drifts at or past 3 sigma on the complex leg in
the same direction as r1. If it comes back clean, the 16% figure in section 5e is
inflated by single-run noise and A1's scope shrinks.

### What is deliberately NOT being run tonight

No parameter is being changed. `equil_ns` stays 6 everywhere except the two
`a050long` runs already in flight; `switch_ps` stays 50 on tier A outside test 2;
`--minimise-end-states` and `--place-site-water` stay off outside their own test
arms. Nothing is being frozen, and the 430 held ada tasks stay held.

---

## 5g. First measurement of the force-field spread — 6 edges, 2026-12-23 20:1x

`A_002__A_050:openff230:r1` finished on the desktop (+2.204 +- 0.296, 2.0 h) and
took the number of edges carrying BOTH force fields from five to six. That is
enough to measure something this project had only assumed.

| edge | gaff2 | openff230 | openff - gaff2 | n |
|---|---|---|---|---|
| `A_002__A_020` | -0.680 | -0.339 | +0.341 | 5/1 |
| `A_002__A_050` | +1.219 | +2.204 | +0.985 | 1/1 |
| `A_005__A_029` | -4.070 | -2.557 | +1.513 | 1/1 |
| `A_014__A_019` | -4.046 | -2.854 | +1.192 | 1/1 |
| `A_014__A_046` | -1.135 | -2.756 | **-1.621** | 1/1 |
| `A_019__A_046` | +0.999 | -0.626 | **-1.625** | 1/1 |

- mean **signed** difference **+0.131** kcal/mol
- mean **absolute** difference **1.213** kcal/mol
- SD of the difference **1.412**, range -1.625 to +1.513
- **one sign flip**: `A_019__A_046`, +0.999 against -0.626

**The two readings of this, and they point opposite ways for a single-force-field
submission.** The signed mean is essentially zero, so neither force field is
systematically stronger or weaker than the other on this series. But the
per-edge disagreement, 1.21 kcal/mol mean absolute, is **the size of the entire
accuracy target** the challenge is scored at.

Taken together those say the same thing twice: **averaging the two is worth more
than choosing between them.** With no systematic offset, the mean of two draws
has roughly 1/sqrt(2) of the spread of one, so a single-force-field prediction
carries about **0.86 kcal/mol from the force-field choice alone**, before any
sampling error. That is the argument for the consensus route in `notes/05_decisions_and_automation.md` rule
on combining GAFF2 and OpenFF, and it is now a measurement rather than a
preference.

**What this is not.** Five of the six differences are single run against single
run. Our best replicate SD on a tier-A edge is 0.207, so a difference of two
single runs carries about sqrt(2) x 0.207 = 0.29 from sampling noise alone --
the observed SD of 1.412 is roughly five times that, so the disagreement is
real, but the individual entries are not precise. And the one sign flip,
`A_019__A_046`, is the least trustworthy edge in the set: it carries a
far-from-zero BAR Conv in **both** force fields (+0.99 gaff2, +0.51 openff230)
and 09j already flags its uncertainty as above the 1 kcal/mol scale. Six edges
is also few. This is a first number, not a correction factor.

### Gate question 3 is now one run from an answer

It reads `pending` only for `A_020__A_050` in openff230, which the desktop
driver started immediately after this one and should finish inside two hours.
Gate 4's gaff2 closure also tightened as a side effect of `A_020__A_050` gaining
a second replicate: **+0.774 +- 0.525 (1.5 sigma)**, from +-0.666. Still inside
its own standing warning that at this error "ok" means "not measured".

---

## 5h. The 15 ns treatment arm landed, and it argues AGAINST raising equil_ns naively

> **CORRECTED by section 5i, written 40 minutes later when the second treatment
> seed landed.** Everything below is drawn from r6 alone. r5 — the same 15 ns
> treatment, different seed — came in at **+2.304**, inside the 6 ns
> distribution, so the -3.4 kcal/mol shift this section attributes to the
> treatment is **not a treatment effect**. The per-leg decomposition and the
> drift numbers below are still correct as measurements of r6. The inference
> drawn from them is not. Read 5i first.

`A_020__A_050` [gaff2] **r6** completed (502394_2, 3.83 h, `equil_ns_complex`
15.0, `equil_ns_water` 6.0 — the complex leg lengthened, the water leg left
alone, as 5c designed it). r5, the second treatment seed, has its complex leg
switches done and is on the water leg.

**ddG BAR = -1.513 +- 0.198.** The flag-off replicates gave +2.691 and +1.886.
That is a move of **-3.4 kcal/mol** from r4.

### The whole swing is in the leg that was lengthened

| run | complex dG | water dG | ddG | complex equil |
|---|---|---|---|---|
| r1 | -29.52 | -40.78 | **+2.691** | 6 ns |
| r4 | -34.54 | -42.43 | **+1.886** | 6 ns |
| **r6** | **-49.54** | -43.21 | **-1.513** | **15 ns** |

The water leg is steady across all three: -40.78, -42.43, -43.21, a spread of
2.4 kJ/mol. The complex leg moved -29.52 -> -34.54 -> **-49.54**. The two 6 ns
runs differ by 5.0 kJ/mol at the *same* setting, so same-setting scatter on this
leg is about 5 kJ; r6 sits **15 kJ beyond r4**, three times that. It is not
scatter.

### Against the registered predictions

**Prediction 1 (primary) — partially met, and the partial is the point.** It
asked for |drift| below the flag floor (5.2 kJ/mol) *and* below 2 sigma.
Measured on r6's complex leg: reverse drift **-5.49 kJ/mol at 2.74 sigma**,
halves **2.4 sigma**. Against r1 (-10.79, 4.16 sigma, halves 4.3) and r4
(-11.78, 5.10 sigma, halves 4.4), the drift has roughly **halved** — but it has
not cleared the bar. **15 ns is better and still not converged.**

**Prediction 4 (registered as risky) — falsified in direction.** It said ddG
should move *toward* the triangle-closure requirement of +1.917 +- 0.372. It
moved **away**, past the requirement and out the other side by 3.4 kcal/mol.

### The uncomfortable implication, stated plainly

**The cycle closed better at the setting the drift diagnostic calls wrong.** At
6 ns, triangle 1 closes to +0.774 +- 0.525. Substituting r6 for the flag-off
mean would open it by about 3.8 kcal/mol. Either the closure at 6 ns was
compensating errors cancelling, or lengthening one leg of one edge has
introduced an error of its own. Cycle closure cannot tell those apart, which is
exactly the failure mode `notes/03_protocol_and_principles.md` Principle 1's corollary warns about.

### A limitation of this test, which is mine and not the protocol's

5c lengthened **only the complex leg**. That was defensible when the hypothesis
was "A_050's bound end state has not converged" — but this edge's **water leg
carries its own drift**: reverse 3.40 sigma on r4, 3.16 sigma on r6, halves 3.1
sigma, and it was never lengthened. Running the two legs at different
equilibration lengths is not obviously more correct than running both at 6 ns;
it is a **different** inconsistency, and ddG is a difference of the two legs. So
this measurement cannot distinguish:

- *6 ns biased the complex leg by 15-20 kJ/mol, and 15 ns is closer to the
  truth*; from
- *15 ns on one leg against 6 ns on the other is itself the error.*

**What it does establish**, and this part is solid: the complex ddG of this edge
is **not converged at 6 ns**, it has moved monotonically with equilibration
length, and it is **still drifting at 15 ns**. We have not found the converged
value. We have shown where it is not.

### What this does to decision A1

It makes it harder, not easier, and that is the honest report. "Raise equil_ns"
looked like a remedy this morning. Tonight it looks like a change that moves a
tier-A edge by 3.4 kcal/mol in the direction that *breaks* the only internal
consistency check the project has, on a leg that is still drifting afterwards,
measured on **one run** of the **worst edge in the set** — chosen precisely
because it was the worst, so it is the least representative one available.

A1 should not be decided on this. What it should trigger is a test that
lengthens **both** legs, and on an edge that is not the pathological one.
Registering that is for the user to approve; it is a parameter study wider than
anything 5c scoped, and the 430 held ada tasks stay held.

---

## 5i. CORRECTION to 5h — the edge is irreproducible, the treatment is not the cause

`A_020__A_050` [gaff2] **r5**, the second 15 ns seed, landed at **+2.304 +-
0.670** — 3.82 kcal/mol from r6's -1.513, which is the same arm with a different
seed. Five replicates of this edge now exist:

| run | ddG | reported err | complex/water equil | arm |
|---|---|---|---|---|
| r1 | **+2.691** | 0.552 | 6 / 6 ns | flag-off |
| r4 | **+1.886** | 0.561 | 6 / 6 ns | flag-off, the 5c control |
| r5 | **+2.304** | 0.670 | **15** / 6 ns | 15 ns treatment |
| r6 | **-1.513** | **0.198** | **15** / 6 ns | 15 ns treatment |
| r7 | **+4.218** | 0.355 | 6 / 6 ns | `--minimise-end-states` |
| r8 | **+2.058** | — | 6 / 6 ns | `--minimise-end-states` (arrived 23:15) |

> **CORRECTED by section 5l.** The three lines that stood here pooled r7 — a
> `--minimise-end-states` run, as this very table says — into the "6 ns"
> group, giving *6 ns (n=3): mean +2.932, SD 1.184*. The table was right and
> the arithmetic under it was not. By arm, with r8 added:

- 6 ns, flag off (r1, r4): n=2, mean **+2.289**, SD **0.569**
- 15 ns (r5, r6): n=2, mean **+0.396**, SD **2.699**
- 6 ns, `--minimise-end-states` (r7, r8): n=2, mean **+3.138**, SD **1.527**
- full range across all six **5.731 kcal/mol**, against a cycle-closure
  requirement of +1.917 +- 0.372 — but **within the planned protocol the spread
  is 0.805**, over two runs. The 5.731 is a range across three protocols.

### What 5h got wrong, and why

5h read r6 against the flag-off runs and concluded the 15 ns treatment moved the
edge -3.4 kcal/mol the wrong way. **r5 is the same treatment and sits inside the
flag-off distribution.** The treatment arm's own SD, 2.699, is larger than the
shift 5h attributed to the treatment. There is no treatment effect to see here;
there is only scatter, and r6 is its low end.

The mistake was reading a two-run arm when one run had arrived — the same error
5c was explicitly designed to avoid, and the reason it specified **two**
treatment seeds. I had the design right and did not wait for it.

### What is actually true, and it is worse than a wrong knob

**This edge is not reproducible at the precision anyone has been quoting it at.**
Replicate SD is at least 1.18 at 6 ns and at least 2.70 at 15 ns, while the
per-run reported BAR error is 0.20-0.67. The reported error understates the real
spread here by a factor of **2 to 5** — against the ratio of **1.22** measured on
the well-behaved `A_002__A_020` over 5 replicates (`notes/03_protocol_and_principles.md`). The per-run error
bar is not a little optimistic on this edge; it is meaningless.

**And the worst offender has the smallest error bar.** r6 reports **0.198**, the
tightest of the five, and is the extreme outlier. Anyone selecting runs by their
quoted precision would pick exactly the wrong one.

### What this does to things already written down

1. **Section 5c's A_050 hypothesis cannot be tested on this edge.** The drift
   diagnostic flagged it and reproduced across seeds and sites, which was real.
   But ddG on the same edge spans 5.7 kcal/mol, so no equilibration-length
   effect smaller than that can be resolved here, and 15 ns against 6 ns is well
   inside it. The hypothesis is neither confirmed nor refuted; it is
   **unmeasurable on this edge**, which is a different and more useful thing to
   know.
2. **Triangle 1's closure error is fiction.** `+0.774 +- 0.525` propagated r1's
   per-run error of 0.552 for this edge. With a replicate SD of at least 1.18,
   the closure's true error is roughly **1.3 kcal/mol**, and gate question 4's
   standing warning — that "ok" means "not measured" — is understated rather
   than cautious.
3. **r7 says nothing about `--minimise-end-states`.** +4.218 is the largest of
   the five, but it is one run on an edge with 5.7 kcal/mol of scatter. The
   state-B arm has to be judged on `A_002__A_020`, where the null exists: r8
   gave -0.461 against the flag-off mean of -0.607, a difference of +0.146,
   inside the registered |delta| < 0.35.

### The one thing that should change in how this project reports numbers

Every ddG quoted so far with n=1 carries a per-run bootstrap error that, on the
evidence of this edge, can understate the replicate spread by 5x. The project
already knew the ratio was about 1.22 on a clean edge. It now also knows that
figure does not transfer to a badly sampled one, and that **nothing in a single
run's own output distinguishes the two cases.** Replicates are not a refinement
here; on some edges they are the only thing that makes the number mean anything.

---

## 5j. The state-B minimisation arm has resolved, and both measurable predictions hold

### Prediction 1 (the strongest) — CONFIRMED

`A_029__A_033` [gaff2] r7 **completed**: ddG BAR **+2.481 +- 0.812**, 2.30 h,
`equil_ns_complex` 6.0 — ordinary tier-A cost. Without `--minimise-end-states`
this edge dies in the first seconds: jobs 502420_1 and 502420_2 ended at
**00:00:16 and 00:00:10**. It now has a finished free energy.

Its complex leg is also, on the drift test, **the cleanest in the whole set**:
forward 0.11 sigma, reverse 0.09 sigma, against the 6 of 38 legs past 3 sigma in
section 5e.

**Two flags on it that must travel with the number.** `JARZ top term 93%` — one
transition of 80 carries 93% of the exponential average, so **CGI and JARZ must
not be quoted for this leg at all** (the +2.727 and +2.330 they report are not
usable; only BAR +2.481 is). And zero work overlap, hysteresis 52 kJ/mol, which
is what the +-0.812 reflects — nearly twice the typical tier-A error.

### Prediction 2 (harmlessness) — CONFIRMED, and comfortably

| | runs | mean | SD | SEM |
|---|---|---|---|---|
| flag **OFF** | r1 -0.698, r4 -0.550, r5 -0.906, r6 -0.588, r7 -0.657 | **-0.6798** | 0.1390 | 0.0622 |
| flag **ON** | r8 -0.461, r9 -0.722 | **-0.5915** | — | — |

Difference **+0.0883 kcal/mol = 0.76 sigma** of the combined SEM. The registered
bound was |delta| < 0.35: it holds with room. The pre-registered **blocking**
condition was a shift of more than 2 sigma on this arm; at 0.76 sigma it is **not
triggered**.

(These five are the merged flag-off runs. The six-run figures quoted earlier,
mean -0.607 SD 0.207, included syntax's own r1 at -0.332, which 09q holds
unmerged as the deliberate site-comparison pair in `notes/03_protocol_and_principles.md`. Either set gives
the same verdict.)

### Prediction 3 — unmeasurable, as section 5i established

It asked `A_020__A_050` r7/r8 to lose the drift and move toward closure. r7 came
in at +4.218 on an edge whose five replicates span **5.731 kcal/mol**. Nothing
can be read from it. This is not a failure of the flag; it is the edge.

### What this does and does not settle for decision A2

**Settled:** the flag does what it was built for, at no measurable cost on an
edge with a five-run null, and it rescues an edge that cannot otherwise run.

**Not settled:** whether +2.481 is *right*. `A_029__A_033` has never completed
without the flag, so no flag-off comparison exists for it — by construction, not
by omission — and r7 is n=1.

**The scope, which the user should see before deciding.** Only **5 of 108 edges**
touch A_033: `A_018__A_033`, `A_029__A_033`, `A_033__A_052`, `A_005__A_033`
(all A_standard) and `A_033__A_048` (C_heavy). So the flag is *necessary* for 5
edges and *harmless* on the rest. But `notes/03_protocol_and_principles.md` Principle 1's corollary forbids
running two edges of one cycle under different settings, and A_033 sits at degree
5 in a graph with 36 triangles, so **applying it only to those 5 is not
available**. The real choice is:

1. **adopt it network-wide** — and rerun the 18 finished runs (decision A3); or
2. **drop A_033 from the network** — which is decision C4, the exclusion rule,
   and costs that species' prediction outright.

**A2 and C4 are therefore the same decision seen from two sides**, and that link
was not visible before tonight.

## 5k The gate reads `ok` on all four — and two reasons that is not a freeze

`A_020__A_050:openff230:r1` finished on the desktop at 129 min, which was the
last run Q3 was waiting on. All four gate questions now return `ok` and 09l
prints *"The parameters can be frozen and the queues filled."* They are not
being frozen: that is the user's decision, and the gate is narrower than its
closing line sounds. What actually changed, and what did not:

**Q3 closed, for real.** openff230 completed all three triangle edges, every
|ddG| plausible, largest gaff2/openff230 gap 0.99 kcal/mol on this triangle.

**Q4 now has a second triangle.** openff230 closes at **-0.722 +- 0.434
(1.7 sigma)** against gaff2's **+0.774 +- 0.525 (1.5 sigma)**. Both inside
2 sigma, and the two miss in **opposite directions**, which is what independent
force fields should do and not what a shared protocol bias would do. But 09l's
own warning stands and section 5i sharpens it: these error bars are built from
per-run reported errors, and on `A_020__A_050` the reported error understates
the replicate spread by **2-5x**. At +-0.525 a 0.5 kcal/mol bias on one edge
would go undetected; at the true spread, nearer +-1.3, so would 1.2. `ok` here
means **not measured**, not *closes*.

**Q1 and Q2 flipped from `pending` to `ok` tonight, and neither flip is new
data.** Both were pending in the 20:xx reading only because that reading was
taken with the system `python3`, which cannot import pmx. See the defect below.
So:

- **Q1 is answered on the charge bridge, not on a tier B/C edge.** At matched
  cost (6.0 ns of switching either way) 50 ps x120 gives 284.05 +- 1.78 kJ/mol
  and 200 ps x30 gives **284.39 +- 1.60**: the means agree to 0.34 kJ/mol
  (0.1 sigma) and 200 ps is more precise by **1.11x**, which is inside the
  resolution of these error bars and should not be quoted as a precision gain.
  Frame spacing differs by design, 80 ps against 320 ps, so the short-switch
  error bar is the more optimistic of the two. The registered 200 ps arm
  (502822, `A_002__A_020` r11/r12) is still running and is the tier-A test;
  this subset is the bridge, subsampled, and it cost no GPU time.
- **Q2 is answered on the two bridge legs only, and section 5e overturns it on
  the wider sample.** Dropping leading transitions moves dG by 0.56 kJ/mol
  (0.4 sigma) on water and 1.28 (1.0 sigma) on complex -- those two legs are
  settled. Across 38 complex legs, **6 (16%) drift >= 3 sigma**. The gate asks
  the question of one run; the audit asked it of nineteen and got a different
  answer. Q2's `ok` is true and not general.

So the gate's four questions are answered and **the protocol is still not
settled**: section 5e (drift that follows the individual run, not the edge or
the force field), section 5i (reported error understates spread 2-5x), section
5g (1.21 kcal/mol mean force-field disagreement over 6 edges), the open water
question B1, and A1/A2 undecided.

### Two defects in the gate itself, both fixed tonight

**1. 09l blamed the data for a missing interpreter.** Every estimator in 09m
returns `None` when `from pmx.estimators import BAR` fails -- the same `None`
it returns when the work values are absent. Q1 read that as absence and
printed *"the 200 ps leg's work values are not on disk ... Re-run that leg
with --keep-raw"* while both files sat there with 120 values each. That
instruction would have spent two hours of GPU time re-running a finished leg
to fix a `PYTHONPATH`. Added `09m.pmx_missing()`; Q1 now names the real cause,
and 09l prints one banner at the top instead of letting four questions each
report a symptom of the same thing. Q2 is the other victim: without pmx its
discard scan vanishes and it falls back silently to the weaker slope test,
which is why it read *"could hide up to 18.3 kJ/mol"* rather than *"settled"*.

**2. Q1's verdict changed between identical runs.** `subset_bar` called pmx's
BAR with `nboots=200` and no seed; pmx bootstraps from the global numpy RNG and
accepts no seed argument. Two runs over the same 120 work values gave the
subset error as **1.46** then **1.71 kJ/mol** -- the difference between *"200 ps
is more precise, by 1.2x"* and *"no better"*. Seeded at 20261223 and raised to
2000 draws (30 work values cost nothing to resample); three consecutive gate
runs now print 1.60 kJ/mol identically. A verdict that moves when nothing moved
is not a verdict, and this one was feeding a switch-length decision.

## 5l A run that cannot say which protocol made it is not a replicate of anything

`A_020__A_050:gaff2:r8` arrived from syntax at 23:15 (BAR **+2.058**), the
second `--minimise-end-states` seed on that edge. Collecting it exposed a chain
of four defects that between them had made a protocol arm invisible to the
analysis machine, and had already corrupted one number in section 5i.

### The arm left no trace in its own output

`--minimise-end-states` is a 09a flag. 09b detects it the right way -- by
whether `em1.gro` exists, the file, not a flag -- and starts eq1 from it. But:

- **`edge_summary.json` did not record it.** 09g's own docstring calls that
  file the single source of truth for a run, and for this it was silent.
- **The job log records the edge and not the flag.** `logs/rbfe_502721_1.out`
  names `A_002__A_020 [gaff2] r8` and nothing about how it was built.
- **`em1.gro` is removed by `tidy()`**, so the evidence 09b used is gone by the
  time anyone reads the run. Checked on all six replicates of `A_020__A_050`:
  no `em1.gro` anywhere.
- **09q never carried the one file that does record it.** The per-run campaign
  log holds 09a's command line verbatim and 09b's own `eq1: starting from
  em1.gro (state B was minimised)`, but it lives in `logs/campaign/`, outside
  `outputs/pmx_runs/`, and the collector's rsync only ever looked at the run
  tree.

So on the desktop, the five flag-on runs were indistinguishable from baseline.

### And 09j duly averaged across them

With nothing on disk to tell the arms apart, 09j globbed `r*` and pooled
whatever it found:

    A_020__A_050 [gaff2]  n=6  ddG = +1.941 +- 1.89 kcal/mol

Six runs, three protocols: two baseline, two with a 15 ns complex leg, two with
state-B minimisation. That mean is of nothing, and the +-1.89 is a scatter no
protocol has -- it is the treatments, read as noise. The arms were deliberate;
the pooling was not.

### Fixed in four places

1. **09b** writes `state_b_minimised` into the summary, from the same
   `em1.gro` test it already uses, while the file still exists.
2. **09q** rsyncs `logs/campaign/` alongside the run tree, and backfills
   `state_b_minimised` onto any run whose summary predates the field, stamped
   with `state_b_minimised_source` naming the log it was read from so it is
   never mistaken for a field the run itself wrote. Run tonight: **27 runs
   stamped**, and the five it marked flag-on are *exactly* the five listed in
   `jobs_bstate.txt` -- `A_002__A_020` r8/r9, `A_020__A_050` r7/r8,
   `A_029__A_033` r7. Two independent records agreeing is what makes this a
   recovery rather than a guess.
3. **09j** compares every run against `production_plan.csv` and keeps only the
   planned arm in the mean, listing each departure by name and value in both
   the printed flags and a `set_aside` block in the JSON.
4. **09q** also treats a provenance field as a result field for cross-site
   comparison, so two sites that ran one edge under different arms now read as
   a conflict rather than agreement.

### What that changes

**Section 5i's "6 ns (n=3): mean +2.932, SD 1.184" was wrong** and is corrected
above: it counted r7, which its own table labels `--minimise-end-states`, as a
6 ns replicate. By arm the edge reads 6 ns flag-off **+2.289** (n=2, SD 0.569),
15 ns **+0.396** (n=2, SD 2.699), flag-on **+3.138** (n=2, SD 1.527).

**Section 5i's conclusion survives, on cleaner ground.** The thing that is wild
on this edge is the 15 ns arm itself -- its two seeds sit **3.817 kcal/mol**
apart, against 0.805 between the two baseline runs. So it is not that a
treatment moved the edge; it is that one arm cannot hold a value. No
equilibration effect is measurable here, as 5i said, and now for a reason that
does not depend on pooling arms.

**Section 5j is unaffected.** Its harmlessness test was flag-off n=5 against
flag-on n=2 on `A_002__A_020`, and the backfill confirms r8 and r9 are the only
flag-on runs of that edge. 09j now prints that same split by itself:
`-0.680 +- 0.14` over 5, with r8 and r9 set aside.

**`A_029__A_033` has no baseline number at all**, and 09j now says so: *"NO
replicate ran the planned protocol: every run of this edge is a treatment arm."*
Its only finished run is the flag-on r7, because the baseline dies in 10-16 s.
That is the whole point of decision A2, stated by the aggregator rather than by
me.

### One thing deliberately not changed

Gate Q4 reads **r1 of each edge**, not 09j's aggregate: gaff2 closure
`-0.698 / +2.691 / -1.219 = +0.774 +- 0.525 (1.5 sigma)`. Now that
`A_002__A_020` has 5 planned replicates and `A_020__A_050` has 2, the same
triangle on aggregates would read **+0.389 +- 0.673 (0.58 sigma)** -- a better
number from more data. Changing what Q4 consumes changes a gate verdict, so it
is left alone and recorded here as decision **A4** for the user.

## 5m Overlap follows dissipation, not tier — so test 2's prediction (b) was unevaluable

> **PARTLY RETRACTED by section 5n (2026-12-24).** Everything below about
> r11 as a *200 ps run* is void: `--switch-ps 200` never reached the mdp and
> r11 ran 50 ps, so the table comparing it against its "own 50 ps null" was
> comparing 50 ps with 50 ps and the line *"4x the switching cost bought
> nothing measurable"* is about a cost that was never spent. The
> **overlap-versus-dissipation measurement over 28 complex legs stands**: it
> was made on the legs themselves and never depended on r11's switch length.
> Prediction (b) is still unscorable on this edge, for the reason given here.

`A_002__A_020:gaff2:r11` landed at 23:55, the first of the two 200 ps runs
(BAR **-0.459 +- 0.172**, 2.17 h, `switch_ps 200` recorded in its summary and
set aside by 09j as off-plan, exactly as it should be). r12 is still running, so
the arm is **not** judged here. What r11 does settle is a premise.

### The premise

Test 2's registered prediction (b) reads *"transitions crossing dG rises above
0/80 — this is the one that matters"*, resting on a diagnostic quoted in
`notes/03_protocol_and_principles.md` as **"0/80 forward and reverse transitions cross dG on every complex
leg examined, hysteresis 38-55 kJ/mol"**. Measured tonight on **every complex
leg with work on disk**, 28 of them:

| hysteresis band | legs | crossings |
|---|---|---|
| < 22 kJ/mol | 11 | **4-11** of 80 |
| 22-30 | 4 | 0-1 |
| > 30 | 13 | 0-3 |

14 of 28 have zero crossings and 14 do not, and which is which is set by
**dissipation, not by tier**. All 28 but one are `A_standard`, and within that
single tier hysteresis runs **13.2 to 55.0 kJ/mol** and crossings **0 to 11**.
So "0/80 on every complex leg examined" described the high-dissipation legs that
happened to be on disk when it was written; it is not a property of tier A, and
the qualifier *"hysteresis 38-55 kJ/mol"* sitting in the same sentence was
already saying so.

`A_002__A_020` is the **lowest**-dissipation edge in the set (13.2-22.4). Its
50 ps runs already cross 5 to 11 times. **Prediction (b) asks whether crossings
rise above zero on an edge where they were never zero** — it cannot be scored,
and the fault is in the registration, not the data. Picking this edge for its
existing n=6 null was right; carrying over a diagnostic measured elsewhere as a
prediction about it was not.

### What r11 shows instead, against its own 50 ps null

The scorable form of (a) and (b) is whether 200 ps moves these quantities out
of the 50 ps distribution **on this edge**. Baseline is the five planned 50 ps
replicates (r1, r4, r5, r6, r7); r8/r9 are the state-B arm and excluded.

| quantity | 50 ps baseline (n=5) | r11 at 200 ps | |
|---|---|---|---|
| hysteresis, complex | 17.14 +- 2.79 kJ/mol | **17.62** | +0.17 SD |
| crossings, complex | 7.4 +- 2.61 of 80 | **7** | -0.15 SD |
| ddG | -0.607 (SD 0.207, n=6) | **-0.459** | abs 0.148 |

- **(a) does not hold on r11.** Hysteresis did not fall; it sits 0.17 SD above
  the 50 ps mean. Quadrupling the switch length dissipated no less work.
- **(b) is unevaluable as written**, and in the scorable form it does not hold
  either: crossings did not rise.
- **(c) holds.** |delta| = 0.148 against a registered bound of 0.4.

Read together, on this run: **four times the switching cost bought nothing
measurable on a tier-A edge.** If r12 agrees, that is an argument for keeping
50 ps -- the opposite of where the three converging lines in `notes/03_protocol_and_principles.md` pointed,
and it would be the only tier-A measurement among them.

One run of two. r12 decides whether this is the arm or the seed.

### And it supports A1 rather than B3

r11's complex leg still drifts at 200 ps: rev **+7.8 kJ/mol (2.98 sigma)**, first
and second halves apart by **4.7 kJ/mol (3.1 sigma)**, fwd -5.2 (2.06 sigma).
09m's own reading applies unchanged -- *"the end state was still relaxing;
lengthen equil_ns, not the switches"*. The drift that sections 5e and 5i are
about is not a switching artefact: it survives a 4x longer switch untouched.

### Consequence for decision B3

B3 is framed as *"keep 50 ps on tier A?"*, and the tier is the wrong unit. The
quantity that decides whether a switch is too fast is the edge's dissipation,
and that varies **4x within tier A** (13.2 to 55.0 kJ/mol). A per-tier switch
length cannot track a per-edge quantity. Whether to make switch length a
function of measured hysteresis instead of tier is a protocol change and so the
user's call; recorded as **B4**.

## 5n The 200 ps arm never ran at 200 ps

`A_002__A_020:gaff2:r12` arrived at 02:01 (BAR **-0.612**), completing what was
supposed to be the 200 ps arm. Scored against the 50 ps baseline it looked like
a clean null:

| quantity | 50 ps (n=5) | "200 ps" (n=2) | |
|---|---|---|---|
| ddG | -0.680 +- 0.139 | -0.535 +- 0.108 | 1.46 sigma |
| hysteresis | 17.14 +- 2.79 | 17.609 +- **0.021** | 0.38 sigma |
| crossings | 7.4 +- 2.61 | 9.0 +- 2.83 | 0.69 sigma |
| wall hours | 2.536 +- 0.267 | 2.389 +- 0.304 | 0.60 sigma |

**The wall time is what gave it away.** 80 switches at 200 ps is 16 ns of MD
against 4 ns at 50 ps; it cannot cost the same 2.4 h, let alone slightly less.
Checked on the cluster, in the mdp GROMACS was actually given:

    r4   dt = 0.002   nsteps = 25000      <- 50 ps, baseline
    r11  dt = 0.002   nsteps = 25000      <- 50 ps
    r12  dt = 0.002   nsteps = 25000      <- 50 ps

All three ran **50 ps**. And the hysteresis agreeing to **0.021 kJ/mol** across
the two "treatment" runs, against a 2.79 spread among the baselines, was the
other tell: that is not a treatment reproducing, it is the same protocol twice.

### Why `--switch-ps 200` did nothing

09b resolves the switch length per leg, and the per-leg value wins:

    key = f"switch_ps_{leg}"
    switch_ps = int(plan[key]) if plan.get(key) else int(plan["switch_ps"])

`production_plan.csv` ships **`switch_ps_complex` and `switch_ps_water` on every
row**. So `--switch-ps`, whose help text reads *"override switch_ps (both
legs)"*, set the one key that nothing reads and left the two that are read at
50. It printed `OVERRIDE switch_ps = 200`, wrote `"switch_ps": 200` into
`edge_summary.json`, and ran the baseline protocol. Two 2.2 h runs spent
measuring the thing they were the control for.

`--equil-ns` escapes the same bug only by luck: the plan has **no**
`equil_ns_complex`/`equil_ns_water` columns, so its fallback branch is the live
one. The 15 ns arm of section 5c used `--complex-equil-ns`, which sets the
per-leg key directly, and is unaffected -- confirmed on disk: r5 and r6 record
`equil_ns_complex 15.0` and section 5i's figures stand.

### What caught it, and what should have

The per-leg record `legs.<leg>.switch_ps` held the truth the whole time, written
after the mdp was built rather than from the request. Checked across all 29
runs on disk, exactly **two** disagree with their own legs -- r11 and r12, and
nothing else. The detector was already in the data; nothing was reading it.

Four changes:

1. **"Both legs" now means both legs.** `--switch-ps X` sets
   `switch_ps_complex` and `switch_ps_water` as well, unless a per-leg flag was
   given explicitly, which still wins as the more specific request. Same for
   `--equil-ns`, which has the latent form of the bug. Verified: with the fix
   the mdp is handed 200 ps.
2. **The summary records what ran, not what was asked.** Top-level `switch_ps`
   is taken from the legs' own value, and `switch_ps_complex` /
   `switch_ps_water` are written alongside `equil_ns_{leg}` so one field can
   never stand for two different numbers.
3. **r11 and r12 are relabelled** to `switch_ps 50`, with
   `switch_ps_corrected` recording the old value and why. Their ddG values are
   untouched and are perfectly good data: 09j now reads
   `A_002__A_020 [gaff2] n=7 ddG = -0.639 +- 0.14`, seven planned replicates,
   the best-characterised edge in the project.
4. The 200 ps test is **re-registered and resubmitted** as r13/r14 with
   `--complex-switch-ps 200 --water-switch-ps 200`, which hits the keys that are
   actually read. Predictions unchanged from 5f except that (b) is replaced by
   the scorable form in 5m: whether crossings rise **against this edge's own
   50 ps distribution of 7.4 +- 2.61**, not above zero.

### What this does and does not change

- **Decision B3 is back where it was.** Section 5m's "first actual tier-A
  measurement" was not one. Gate Q1 (the charge bridge, subsampled) remains the
  only switch-length measurement this project has, and the tier-A question is
  **unmeasured**, not answered. B3 and B4's rows are corrected accordingly.
- **A1 is unaffected and still supported.** The drift r11 showed (complex rev
  2.98 sigma, halves 3.1 sigma) is a 50 ps run drifting, which is simply one
  more instance of what sections 5e and 5i are about. What it cannot now do is
  show that drift survives a longer switch -- that claim came from believing
  the label, and is withdrawn.
- **Section 5m's 28-leg overlap measurement stands**, and so does B4: hysteresis
  varies 4x within `A_standard` and crossings 0-11, measured from the work
  values of each leg. None of it went through the switch_ps field.

### A correction has to be made where the file was written

Relabelling r11 and r12 on the desktop alone made 09q report both as
*"computed at both sites -- NOT merged"*, with identical BAR values on either
side and `switch_ps` as the only differing field. They were computed once. The
conflict was manufactured by correcting the analysis machine's copy while the
cluster's own copy -- the one staging re-fetches from -- still said 200.

So the same correction was applied at `syntax:/gpfs/.../outputs/pmx_runs`, with
the identical `switch_ps_corrected` text, under the same assertions (`legs` must
read 50, top level must read 200) so it could not run twice or on the wrong
file. 09q is back to the one deliberate site comparison, `A_002__A_020:gaff2:r1`.

The general rule this project has to follow: **the computing site holds the
authoritative copy**, and a desktop-only edit to a result file does not fix the
record, it forks it. 09q is built to notice that and did.

## 5o A second edge that cannot run without state-B minimisation — and the first tier-B cost

`A_036__A_043` [gaff2] r11, the `B_extended` half of test 3, **failed** after
202 min. SLURM called the array task COMPLETED, exit 0:0, because the wrapper's
status is the campaign pass and not the run; 09g itself reported it correctly as
*"FAILED (exit 1) after 202 min — failure 1/2"*, and 09q found no
`edge_summary.json`, so nothing downstream was misled.

### How it failed

The **complex leg finished cleanly**. The **water leg's eq1 exploded at step 4**:

    Step 4, time 0.008 (ps)  LINCS WARNING
    relative constraint deviation after LINCS: rms 6.390895, max 21.681913
         10     52   91.0    0.1566   2.4880      0.1097
    step 4: One or more water molecules can not be settled.

Constraint rmsd **8.67e-02** against a tolerance near 1e-6, pressure
**-3124 bar**, dVremain/dl **1.1e+04**. Carbon-hydrogen constraints of 0.1097 nm
found at **2.49 nm**. eq0 on the same leg had just completed 6.0 ns in 27.5 min.

There is **no `em1.gro`** in that run, so eq1 started from `em.gro` — minimised
at **state A** — and ran at lambda = 1. That is exactly the failure
`--minimise-end-states` exists to prevent, and exactly the pattern of
`A_029__A_033`.

### Why this changes A2's scope, which was the whole argument

Section 5j scoped A2 by counting edges that touch A_033: **5 of 108**, which
made the flag look like a narrow fix for one awkward species. It is not:

| edge | tier | leg that died | mechanism | n_dummy_heavy |
|---|---|---|---|---|
| `A_029__A_033` | A_standard | complex | CUDA error 700, 10-16 s | **1** |
| `A_036__A_043` | B_extended | **water** | LINCS, step 4 | **11** |

Different tier, different leg, different mechanism, and the two sit at
**opposite ends of the dummy-atom distribution** — 1 and 11 against a network
range of 0 to 11, median 4. So **n_dummy_heavy does not screen for this**, and
neither does tier or leg. I cannot hand the user a list of the edges at risk;
the two known failures bracket the whole network.

What is now established is that running state B from a state-A minimum is a
**failure mode of the protocol, not a property of A_033**, and it has cost
3.4 h of GPU time on this edge alone. A2 is no longer "adopt a flag for five
edges" but "adopt the flag that decides whether an arbitrary edge runs at all".
Still the user's decision, and still bound to C4 and to Principle 1's corollary.

### The tier-B cost, which the test existed for

The complex leg's numbers survive in the log even though no summary was
written. `B_extended`, 100 switches x 100 ps, 6 ns equilibration:

- equilibration **64.6 min** (both end states concurrently)
- switch AB **54.4 min** at 32.7-35.0 s/switch, switch BA **53.7 min**
- **leg complex done in 2.90 h**, BAR dG -344.88 kJ/mol
- water leg eq0 **27.5 min** before the crash

Against measured `A_standard`, over the 7 runs whose wall time is honest cost:

| | complex | water | total |
|---|---|---|---|
| A_standard measured (n=7) | 1.573 h | 0.741 h | **2.314 h** |
| A_standard planned | | | 1.75 h |
| B_extended measured | **2.90 h** | *(1.37 h est.)* | *(4.27 h est.)* |
| B_extended planned | | | 3.2 h |

The water estimate is the tier-A water/complex ratio of **0.471** applied to the
measured complex leg; the water leg's own eq0 ran at 0.426 of the complex leg's,
so the ratio is about right, but it is an extrapolation and marked as one.

Two things follow, and they point opposite ways:

- **The plan's tier ratio is good.** Estimated B/A is **1.85** against a planned
  1.83 — 0.9% apart.
- **Every syntax measurement runs about a third over plan.** A_standard on
  syntax is **34%** over its 1.75 h and B_extended about **30%** over its 3.2 h.

> **CORRECTED the same night, 04:48.** The version of this said the plan's hours
> were *"uniformly optimistic by about a third"* and extrapolated C_heavy from
> 6.5 h to ~8.6 h. `A_018__A_035:gaff2:r2` then finished on the desktop in
> **6.726 h** — **3.5% over** a 6.5 h plan, not 32%. The overrun is not uniform
> and is not the plan's: it tracks the **host**. Split out:
>
> | tier | ada (4090) | desktop (4090) | syntax (A40) | plan |
> |---|---|---|---|---|
> | A_standard | **1.492** (n=1) | **2.145** (n=1) | **2.351 +- 0.176** (n=5) | 1.75 |
> | C_heavy | — | **6.726** (n=1, bridge) | *running* | 6.5 |
>
> The plan's figures sit among the **4090** measurements and every **A40**
> measurement is 30-34% longer. That is a hardware statement, not an estimating
> error, and it is consistent with the earlier finding that this project's
> capacity figures were set from a card the work no longer mostly runs on.
>
> **What is confounded, and must not be glossed:** there is one run per 4090
> host and they are different edges (1.492 h on `A_001__A_017`, 2.145 h on
> `A_020__A_050`) — a 44% spread between two cards of the same model, which is
> edge-to-edge variation, not hardware. The C_heavy point is a **charge bridge**
> and the only complete one. So "the A40 costs a third more" is the reading the
> data supports and not yet a measurement. `A_001__A_007` on syntax will give
> the first non-bridge C_heavy figure and the first C_heavy on an A40 at once.
>
> The water/complex ratio also moves with host and tier and should not be
> carried between them: syntax tier A **0.435**, desktop tier A 0.696, desktop
> C_heavy 0.647. Using syntax's own 0.435 rather than the mixed 0.471, the
> B_extended water leg comes to 1.26 h and the total to **4.16 h**, which is the
> +30% quoted above.

For **B2** this changes the question from "the plan is wrong by a third" to
"which machines will January's runs be on". Work placed on the A40s needs
**x1.3** on every plan hour; work on a 4090 appears to need roughly x1.0.

### Re-run

Resubmitted as-is, at plan settings, rather than with `--minimise-end-states`:
whether this failure is reproducible is what separates a protocol gap from a bad
velocity seed, and section 5i's lesson was not to read one run. If it fails
again the remedy is known and A2 gains its second independent edge. Running it
with the flag now would measure the cost of a variant nobody has adopted and
confound the one number the test exists for.

### 5o addendum — the tier-B retry failed again, differently

`A_036__A_043` r11 was resubmitted at plan settings and failed again, after
**71 seconds**, reported by SLURM as `COMPLETED 0:0` and by 09g correctly as
`FAILED (exit 1) after 1 min`. The complex leg was reused intact (0.02 h, BAR
-344.88 kJ/mol, identical), so only the water leg ran.

**It is not the same failure.** First attempt: eq0 completed 6 ns, then **eq1**
exploded with LINCS at step 4 from a state-A minimum. Second attempt: **eq0**
itself died with **CUDA error #717 (cudaErrorInvalidAddressSpace)** before it
had run. Different end state, different mechanism.

So the question section 5o set out to answer -- is the eq1 explosion
reproducible? -- is **still unanswered**, because the second attempt never
reached eq1. What the second failure did do is add evidence to the separate
open CUDA defect in `notes/03_protocol_and_principles.md`, where it fits neither standing hypothesis: the
edge contains no A_033, and it was the only one of our jobs on its node.

`A_036__A_043` has now cost **3.4 h** and failed twice. The tier-B cost figure
still rests on the complex leg alone (2.90 h measured) with the water leg
extrapolated. Resubmitted once more; if the third attempt reaches eq1 and
explodes there, the reproducibility question is answered and A2 gains its second
independent edge. If it dies in eq0 again, the CUDA defect is the thing blocking
this measurement and not the protocol.

## 5p Test 4 resolves: the drift did not reproduce, but the overlap pathology did

`A_014__A_046:gaff2:r11` landed (BAR **-1.989 +- 0.363**). r1's complex leg was
the **worst drift in the whole set** — 5.2 sigma reverse, 3.3 sigma forward,
opposite signs. The registered prediction was that if the drift belongs to the
equilibration rather than to one trajectory, r11 drifts at or past **3 sigma on
the complex leg in the same direction**.

**It does not.** Same edge, same force field, same protocol, same site, new seed:

| leg / direction | r1 | r11 |
|---|---|---|
| complex fwd | **-8.5 kJ/mol, 3.3 sigma** (halves 2.8) | -2.40, **0.57 sigma** (halves 1.2) |
| complex rev | **+18.1 kJ/mol, 5.2 sigma** (halves 5.9) | -1.49, **0.4 sigma** (halves 0.4) |
| water fwd | +0.83, 0.37 sigma | -2.98, 1.54 sigma |
| water rev | +1.59, 0.78 sigma | **-5.71, 2.64 sigma** (halves 2.8) |

The reverse drift did not merely shrink, it **changed sign**: +18.1 kJ/mol
became -1.49. So the registered second branch fires — **the 16% in section 5e is
inflated by single-run noise.**

### What I did not predict: the drift moved legs

r1's water legs were clean (0.37 and 0.78 sigma) and r11's water reverse leg is
the drifting one (2.64 sigma, halves 2.8 sigma). The drift did not disappear; it
turned up somewhere else in the same edge. Across the two runs this edge has
**2 of 8 leg-directions past 3 sigma, and no two in the same place**. That is a
per-run lottery, and it is exactly what section 5e meant by the drift following
"the individual run, not the edge or the force field" — now demonstrated on a
matched pair rather than inferred across edges.

### What did reproduce, precisely

| quantity | r1 | r11 |
|---|---|---|
| complex crossings | 0/80 fwd, 2/80 rev | 0/80 fwd, 1/80 rev |
| complex hysteresis | 33 kJ/mol | 38 kJ/mol |
| JARZ top term, complex rev | **98%** | **99%** |

So on one edge, one protocol, two seeds: **the overlap pathology reproduces and
the drift does not.** That dissociation is the result worth keeping. It fits
section 5m — overlap tracks dissipation, which is a property of the
transformation and so reproducible — and it means the two diagnostics are
measuring different things and must not be treated as one "this leg looks bad"
signal. CGI and JARZ remain unquotable on this edge's complex reverse leg in
both runs, which is a property of the edge.

### What this does to A1, honestly

The prediction said A1's scope shrinks, and in one sense it does: section 5e's
six flagged legs are **not a list of edges to fix with longer equilibration**,
and re-running them is not the remedy. But the hazard has not gone away, it has
been relocated, and that is not obviously better:

- If ~16% of complex legs drift past 3 sigma **at random**, then every
  production run carries that risk and no edge is safe by having once looked
  clean. A1 cannot be answered by re-measuring the flagged edges.
- The measurement that would answer it is whether the **hazard rate falls with
  `equil_ns`**, which needs many runs at each length, not two. That is far more
  expensive than the test section 5c designed, and section 5i already showed
  `A_020__A_050` cannot carry it.
- So A1's scope shrinks in what must be re-run and **grows in what must be
  measured**. I am not going to report that as progress.

The ddG consequence is the familiar one: **-1.135 +- 0.300** against
**-1.989 +- 0.363**, which is **1.81 sigma** apart, with a replicate spread of
0.60 against a mean reported error of 0.33 — a ratio of **1.8**, one more
instance of section 5i's understatement.

## 5q. Two diagnostics that did not have the margin to answer their question

The CUDA fault blocking the tier-B cost measurement has now had two dedicated
diagnostics, and the honest summary of both is that they ran too short to
count.

`cudabugC` (504974) ran `A_036__A_043`'s water `eq0.tpr` three ways with no MPS
daemon: the multi-arch build ran clean, the sm_89 build failed for the known
unrelated reason (an sm_89 binary cannot JIT down onto an A40's sm_86), and an
all-CPU arm ran clean. `cudabugD` (505164) then added the control C lacked —
the same GPU arm with 09h's MPS block verbatim — and ran clean twice. Read at
face value that exonerates MPS, the build and the structure all at once, which
should have been the first warning: a diagnostic that clears every suspect has
usually not reached the crime.

Both arms ran **4000 steps**. I had justified that length by reading the
failing `eq0.log` and finding only `Step 0` in it, and concluding the run died
at startup. That conclusion does not follow. The eq0 mdp has **`nstlog =
5000`**, so step 0 is the only entry *any* run that died below step 5000 could
possibly have written, whether it died at step 1 or step 4999. The log says the
fault is somewhere under step 5000; it says nothing more precise than that. So
the two diagnostics covered 4000 of the ~5000 steps in the window — most of it,
and not past it. A fault at step 4200 is missed by both, by 200 steps, and
reported as "clean".

`cudabugE` (505217) is the same comparison with margin: **20000 steps**, which
is ~61 s of mdrun at D's measured 12.15 s per 4000 steps, clearing the window
four times over, under both MPS conditions and **twice each**. Twice each
because production gave two *different* fault codes (717, then 700) on input
that was byte-for-byte identical, so this fault is not deterministic and one
clean pass is not evidence. Until E reports, MPS is **not** exonerated and
nothing about 09h should change — and that change is the user's call regardless,
since the daemon is a measured 3.09x on the switching stage.

## 5r. The C1 water test, before its second replicate lands

`A_018__A_035` r11 is in at **BAR +1.632 +- 0.759** (9.067 h); r12 is still
running. The test is not judged here. Two things about its registered
predictions have to go on the record *before* r12 lands, because both are
problems with the predictions rather than with the result.

**Prediction 1 cannot be scored as registered.** Its registered form is "with
the water placed, 09s reports the site occupied in both end states for both
replicates — no split", and the measurement it was registered against was
trajectory-wide: r1 gave 120/151 frames in eq0 and 0/151 in eq1. Cluster runs
tidy `eq*.trr`, and these were submitted without `--keep-raw`, so the
trajectories are gone and only final frames survive. That is my error in
submitting the test, not a property of the result.

What the surviving final frames show, with `*` for occupied:

```
r11  eq0  C1: 1.62   C12: 1.48* C8: 4.70  C4: 2.14
r11  eq1  C1: 6.49   C12: 1.10* C8: 5.34  C4: 2.16
r12  eq0  C1: 1.38*  C12: 1.19* C8: 4.92  C4: 2.22
r12  eq1  C1: 1.11*  C12: 1.31* C8: 4.85  C4: 2.33
```

r11 still shows the split — and note that its eq0 figure of 1.62 A is **0.02 A
outside the 1.6 A cutoff**, which is exactly the distinction 09s's own comment
says the data does not support, so eq0 should be read as occupied-or-near-enough
and not as a second empty state. The split in r11 rests on **eq1 at 6.49 A**,
which is past the 3.0 A absent line and is not a borderline call. r12's final
frames show C1 occupied in both end states. So on a one-frame readout the two
replicates disagree on the primary outcome, which is the weakest possible form
of this measurement and the reason prediction 1 was registered over frames in
the first place.

**Prediction 2's bound is miscalibrated and is recalibrated here, not after the
fact.** It reads `|ddG(water) - (-0.586)| < 0.4 kcal/mol`, taking -0.586 as "the
no-water value" from r1 alone and 0.4 from `A_002__A_020`'s tier-A replicate SD
of 0.207. Neither input belongs to this edge. This edge's own two no-water
replicates are r1 **-0.586 +- 0.474** and r2 **-2.087 +- 0.676**, which are
**1.501 kcal/mol apart** — so the bound was set at roughly a quarter of the
edge's own replicate scatter, and almost any result would have "failed" it.
The comparison this test can actually support is between two distributions:
the no-water replicates (r1, r2, and r3 still running on the desktop) against
the with-water replicates (r11, r12), judged on whether the two means differ by
more than the pooled scatter of about 1.1 kcal/mol. On the single-run figures
available now that difference would be +1.632 against a no-water mean of -1.337,
i.e. ~3.0 kcal/mol, but a two-against-two comparison at this scatter is not
something to quote, and r12 and r3 both have to land first.

## 5s. The CUDA fault does not reproduce in isolation, and it tracks a node

`cudabugE` (505217) ran the diagnostic with the margin sections 5q said it
needed: **20000 steps**, four times the window the fault must lie inside, under
both MPS conditions, twice each, on `A_036__A_043`'s water `eq0.tpr`. All four
arms:

```
mps_long:     ran 20000 steps clean (last logged step 20000)
mps_long_2:   ran 20000 steps clean (last logged step 20000)
nomps_long:   ran 20000 steps clean (last logged step 20000)
nomps_long_2: ran 20000 steps clean (last logged step 20000)
```

The production command line is now known to be identical, which closes the last
easy escape. From the failing run's own log:

```
gmx mdrun -deffnm eq0 -ntmpi 1 -ntomp 5 -nb gpu -pme gpu -bonded gpu \
          -pin on -pinoffset 0 -pinstride 1
```

— the same flags and the same thread count the diagnostic used. So **the input
file, the build, the MPS daemon, the command line and the run length are all
cleared**, and MPS in particular is exonerated: it is not the thing to change
in 09h, which is just as well, since the daemon is worth a measured 3.09x on
the switching stage.

What the diagnostics could not vary is **where they ran**. Every clean arm —
C, D and E — landed on **syn05**. Both tier-B attempts that died landed on
**syn07**:

| job | node | elapsed | outcome |
|---|---|---|---|
| 504021_1 | syn07 | 00:01:11 | CUDA fault |
| 504266_1 | syn07 | 00:01:11 | CUDA 700, eq0 and eq1 |
| C / D / E | syn05 | — | 7 arms, all clean |

Two failures at **identical elapsed time, to the second**, is far too
repeatable for a random memory fault, and it is the same 71 s both times. Both
ran from the `a40` partition on A40 cards, so the card *model* is not the
variable. One detail worth checking rather than believing: syn07 advertises
`gpu:A40:7` where syn05 has 8 and syn06 has 6 — an odd count for a GPU server,
though node configurations differ legitimately and 6 is odd in the same way.

Two things this does **not** establish. Co-residency is not the mechanism:
504021_1 died on syn07 at 04:03 with no other job of ours on the node, and the
two `sw200b` tasks that joined syn07 at 04:05 and 04:14 have since run for over
two hours beside a third MPS daemon without trouble. And my earlier note that
the fault had appeared "across three nodes" rests on logs that are no longer on
disk; it should be treated as unverified rather than as evidence against a
single-node explanation, since the two instances that *can* still be checked
both say syn07.

`cudabugF` (505247) is E pinned to `--nodelist=syn07`, recording the physical
card's index, UUID and uncorrected ECC count along with any MPS daemons already
present, so a failure can be attributed to the node or to one card inside it.
It is queued behind syn07's own GPUs. If it fails there having passed on syn05,
the tier-B cost measurement was never blocked by anything about the protocol —
it was blocked by a machine, and the fix is a `--exclude` on submission rather
than any change to the method.

## 5t. The node theory died too, and the variable was concurrency all along

`cudabugF` (505247) ran E's four arms pinned to **syn07**, the node both tier-B
attempts died on, and all four were clean at 20000 steps. So section 5s's node
correlation was a coincidence of two data points, and I am retracting it as a
hypothesis while keeping the measurement that produced it.

Two corrections to 5s before the rest. First, a unit error of my own: GROMACS's
`Time:` line prints **core-seconds then wall-seconds**, and I read D's `12.150`
as wall time when the wall figure was `2.432`. So 4000 steps was 2.4 s, not 12
s, and 20000 steps is ~12.6 s rather than the ~61 s I claimed — F's whole job
taking 63 s for four arms is arithmetic, not an anomaly. The coverage argument
survives: the failing run died **one second** into mdrun (mdrun started
05:11:38, log written 05:11:39), so ~1600 steps, and 20000 steps is still more
than ten times the window. Second, two further suspects were checked and
cleared on the way: 09h's unconditional `export CUDA_VISIBLE_DEVICES=0` is only
safe on the branch where the MPS daemon actually started, but both failing jobs
logged `MPS serving CUDA_VISIBLE_DEVICES=0` with no failure branch, so SLURM had
given us index 0 anyway and the override was a no-op; and the failing run's own
log reports exactly one compatible A40, so it was not pointed at another job's
card.

What eight clean arms never varied is **concurrency**. D's arm was named
`mps_single` and that is what every arm was. Production is not a single client:
in the failing run **`eq0.log` and `eq1.log` carry the same mtime to the
second**, so the λ=0 and λ=1 equilibrations run *simultaneously* through one MPS
daemon. That is why 09h asks for 10 CPUs and gives mdrun `-ntomp 5` — two
clients, five threads each — and MPS is in the pipeline precisely to let them
share the card.

| suspect | status | how |
|---|---|---|
| the input `tpr` | cleared | 8 arms on the identical file |
| the hybrid topology | cleared | same, and two codes from one file |
| the build | cleared | multi-arch clean; sm_89 fails for an unrelated reason |
| MPS daemon | cleared | clean with and without, twice each |
| run length | cleared | 20000 steps vs a window of ~1600 |
| mdrun flags | cleared | production's command line is byte-identical |
| the node | cleared | F clean on syn07, where both attempts died |
| the card / `CUDA_VISIBLE_DEVICES=0` | cleared | one compatible A40; override a no-op |
| co-resident jobs | cleared | 504021_1 died alone; neighbours untouched since |
| **two concurrent clients** | **untested until now** | every arm ran one |

A race between two clients initialising on one device is also the first
hypothesis that explains the two things single-client testing could not: two
**different** fault codes (717, then 700) from byte-identical input, and death
about one second in, which is when both clients are allocating. It would also
reframe attempt 1, whose eq1 "LINCS explosion at step 4" I attributed to
equilibrating at λ=1 from a state-A minimum — a concurrent client corrupting
memory produces that signature just as readily, and attempt 1's eq1 was running
beside its own eq0.

`cudabugG` (505398) is the test: the same `eq0.tpr` run **twice at once** under
one daemon with production's `-pinoffset 0` and `-pinoffset 5`, repeated, then
the same pair with no daemon — which is production's own fallback path and needs
to be known good either way. It is queued. If the pair reproduces the fault and
the singles did not, the tier-B blockage is a concurrency bug in how 09h and 09b
share one GPU between the two end-state equilibrations, and the cheapest correct
fix is to serialise eq0 and eq1 — which costs wall time on every edge and is
therefore the user's call, not mine.

## 5u. syn05 rebooted under a 9h40m run, and I cannot fully exclude my own part in it

At **06:47:26** SLURM marked **syn05 DOWN** with `Reason=Node unexpectedly
rebooted`; its `BootTime` is 06:45:34. The casualty is **`502821_2`**, the C1
water test's **r12**, which had been running **9h36m** on that node. It was
requeued rather than killed — `Restarts=1`, `RunTime` back to 00:00:00 — and is
now queued to start again at about **10:53 on syn07**. Its sibling r11 finished
at 05:46:18, an hour before the reboot, so r11's **+1.632 ± 0.759** is safe and
already collected.

Fifteen minutes earlier, at **06:32:19**, **syn03** went to DRAIN with
`Reason=Kill task failed`. Every other GPU node booted in October or November,
so these two are the morning's only disturbances and they happened together.

The part I have to state rather than leave implicit: **syn05 is where I ran
three of the CUDA diagnostics**, C at 05:46, D at 06:05 and E shortly after,
each starting an MPS control daemon and killing it again, on a node that was
also carrying r12's own MPS daemon. The node rebooted within roughly half an
hour of the last of them. I cannot prove that sequence is causal and I cannot
prove it is not. What argues against it is syn03: it degraded fifteen minutes
earlier, I had run nothing on it today, and two nodes failing in one quarter of
an hour looks like something cluster-wide rather than like my jobs. What argues
for caution is that repeatedly starting and stopping MPS daemons is exactly the
kind of driver-level churn that can take a node down, and I did it three times
in an hour on the node that went down.

Either way the cost is real and it is the user's: **the C1 water test's second
replicate lost 9h36m and will not land until roughly 20:00**, so B1 cannot be
decided today on the schedule I had assumed. Two practical consequences. The first I tried to act on and could not: a
diagnostic should not share a node with a live production run, so I cancelled
`cudabugG` and tried to resubmit it with `--exclude=syn05,syn06,syn07`, the
nodes holding our work. `sbatch` refused -- **the `a40` partition is exactly
those three nodes**, so on this cluster an A40 diagnostic cannot be kept off
production's nodes at all, and the advice is unfollowable rather than merely
unfollowed. It went back as **505467** with no exclusion. Moving it to `a10`
would dodge the collision but would not be the same test, since the fault is an
A40 fault. So the real mitigation is the opposite one: run fewer, longer
diagnostics rather than three in an hour, and prefer the window after a
production run finishes. And when r12
restarts, its partial tree is still on gpfs (1150 files; the complex leg's
`analyse.stdout` is from 04:06, so that leg had finished), which is the first
thing to check: whether 09b resumes from the finished complex leg or redoes it.

## 5v. Concurrency does not reproduce it either, and the one log that would have said why is deleted

`cudabugG` (505467) ran `A_036__A_043`'s water `eq0.tpr` **twice at once** under
one MPS daemon with production's `-pinoffset 0` and `-pinoffset 5`, repeated,
then the same pair with no daemon. All six clients:

```
mps_pair:     clientA clean 20000 steps   clientB clean 20000 steps
mps_pair_2:   clientA clean 20000 steps   clientB clean 20000 steps
nomps_pair:   clientA clean 20000 steps   clientB clean 20000 steps
```

So concurrency is dead as a hypothesis too, and section 5t's table is now
complete with every row cleared. The concurrency itself was real — the campaign
log says so in its own words, `equilibration done in 23.1 min (2 end states
concurrently)` — it simply is not sufficient to produce the fault.

Fourteen client-runs across two nodes, both MPS conditions, single and paired,
have failed to reproduce something that production hit three times. More
isolated arms are not the next step; the thing to do is let the real campaign
fail once more while recording what it refuses to record now.

And there is a specific gap to close first. 09h sets
`CUDA_MPS_LOG_DIRECTORY="${MPS_ROOT}/log"` and installs `trap cleanup EXIT`
with `rm -rf "$MPS_ROOT"`. **The MPS server's own log is therefore deleted on
the way out of every job, including every failing one.** The CUDA runtime error
GROMACS prints is the client's view; the MPS server log is the only place the
*server's* view of a client fault is written, and we have thrown away three
copies of it. Preserving that directory is the single most informative change
available, it alters no simulation parameter, and it is still an edit to 09h —
so it is recorded here and in `notes/05_decisions_and_automation.md` as a decision rather than made. A
fourth attempt launched *before* that change would most likely fail in the same
71 seconds and teach nothing, which is why none has been submitted.

## 5w. The 200 ps arm's first real replicate, recorded but not yet judged

`A_002__A_020:gaff2:r14` finished in **4h59m** on syn07 and is the first run in
this arm whose switches genuinely lasted 200 ps: the mdp on the cluster reads
`dt = 0.002, nsteps = 100000`, and `switch_ps`, `switch_ps_complex` and
`switch_ps_water` are all 200, so the section 5n fix holds where the flag
silently failed before.

Against section 5m's scorable form, all four quantities move the way longer
switches should move them:

| quantity | baseline (50 ps) | r14 (200 ps) | |
|---|---|---|---|
| ddG | −0.639 (n=7) | **−0.605 ± 0.132** | 0.034 apart |
| complex hysteresis | 17.14 ± 2.79 | **11.24** | 2.1σ lower |
| complex crossings | 7.4 ± 2.61 | **11** | 1.4σ higher |
| wall time | 2.351 ± 0.176 h | **4.983 h** | 2.12x |

The work is also clean in a way the baseline often was not: no drift, stationary
halves, and a JARZ top term of 35% and 48% on the complex legs against the 98–99%
that made CGI and JARZ unquotable on `A_014__A_046`. Water-leg hysteresis is
**2.35 kJ/mol** with 21 crossings.

**This is not the arm's verdict.** r14 is one run of a two-run arm and `r13`
(504023_1) is still switching at 5h15m. The standing rule is that no arm is
judged on one of its two runs, and this arm in particular was registered after a
defect that a single run had hidden. The numbers above are recorded so that r13
is scored against a prediction already on paper rather than against a story
assembled once both are in.

### 5u addendum — the requeue cost almost nothing, and 09b handled it correctly

syn05 came back and `502821_2` restarted at about 09:50, an hour earlier than
the estimate. More importantly, **the 9h36m was not lost**. 09b resumed from
what was on gpfs, and its own log shows it doing so safely:

```
    leg complex done in 0.02 h: BAR dG = 285.81 kJ/mol
    leg: water  (120 switches x 200 ps, 12.0 ns equilibration)
      eq0: already complete, reusing
      eq1: already complete, reusing
      switch AB: reusing 120 complete dH/dl files
      switch BA: reusing 75 complete dH/dl files
      switch BA: discarded 5 truncated dH/dl files from an interrupted run
```

The finished complex leg was re-analysed in 1.2 minutes rather than re-run, both
equilibrations were reused, and the water leg restarted from switch 75 of 120 in
the reverse direction. The last line is the one that matters: the machinery
**detects truncated dH/dl files from the interruption and discards them**,
which is precisely the corruption risk I flagged when the node went down. It
needed no help.

So 5u's practical conclusion was wrong in the user's favour and is corrected
here: the requeue cost roughly five switches and the time between the reboot and
the restart, not nine and a half hours, and **r12 should land today**. Whether
B1 can be decided today now depends on the desktop's r3, which is in
`water/switchAB`, not on r12.

## 5x. The C1 placement's second replicate reverses the first, and the arm is wider than the one it was meant to tighten

`A_018__A_035:gaff2:r12` landed at **BAR −0.774**, against r11's **+1.632 ±
0.759**. The two with-water replicates are **2.406 kcal/mol apart** — wider
than the no-water pair's 1.501. A placement introduced to cure a sampling
pathology has produced an arm with *more* replicate scatter than the arm it was
meant to fix, which is the opposite of what a fix looks like.

Taking the two arms as distributions, which is the only honest form left after
section 5r: with-water mean **+0.429** (spread 2.406), no-water mean **−1.337**
(spread 1.501, n=2 of 3). The difference of means is **1.766 kcal/mol** against
a pooled standard error of about **1.42**, i.e. **1.25σ** — not a difference
this test can resolve. **The verdict still waits on r3**, the third no-water
replicate, which is at 84/120 forward switches on the desktop.

One pattern is worth recording precisely because it is too thin to claim.
Final-frame occupancy is unchanged now that both runs are complete:

```
r11  eq0  C1: 1.62   eq1  C1: 6.49    (the water left the site in eq1)
r12  eq0  C1: 1.38*  eq1  C1: 1.11*   (it stayed in both end states)
```

The replicate where the placement *took* (r12) gives −0.774, which sits within
0.19 of the no-water r1's −0.586. The replicate where the water escaped eq1
(r11) sits 2.4 kcal/mol away from it. So ddG tracks whether the water stayed
rather than whether it was placed — a coherent reading, and one that would make
"place the water" and "the water is there" different interventions. It rests on
one run per branch and must not be quoted as a finding; it is written down so
that if B1 is ever tested again, the thing to pre-register is **occupancy-
conditioned** ddG, with `--keep-raw` so occupancy is measurable over frames
rather than at one.

Against this, r12 is not a clean run in its own right. Its water leg's reverse
direction drifts **−25.34 kJ/mol across the run (2.63σ)** with halves differing
by 2.9σ, and 09m's reading of that is unambiguous: *the end state was still
relaxing; lengthen `equil_ns`, not the switches*. Its complex reverse leg also
puts **97%** of the exponential average on one transition of 120, so CGI and
JARZ must not be quoted for it. The number that survives is BAR, and BAR alone.

## 5y. VERDICT — 200 ps switches cost 2.4x the wall time and buy nothing measurable

`A_002__A_020:gaff2:r13` landed at **BAR −0.657** in **6h23m**, completing the
arm. Judged on both runs, as registered, against section 5m's scorable form:

| quantity | baseline, 50 ps | r14 | r13 | arm mean | verdict |
|---|---|---|---|---|---|
| ddG | −0.639 (n=7) | −0.605 | −0.657 | **−0.631** (spread 0.052) | **same answer**, 0.008 apart |
| complex hysteresis | 17.14 ± 2.79 | 11.24 | **18.23** | 14.74 (spread 6.99) | **0.69σ — no reduction** |
| complex crossings | 7.4 ± 2.61 | 11 | **5** | 8 (spread 6) | **no improvement** |
| wall time | 2.351 ± 0.176 h | 4.983 h | 6.392 h | 5.688 h | **2.42x** |

**The arm's own two runs disagree on the two quantities the test was about.**
r14's hysteresis of 11.24 sat 2.1σ below the 50 ps baseline; r13's 18.23 is
indistinguishable from it (0.39σ). Their spread of 6.99 kJ/mol is **larger than
the baseline's own SD of 2.79**. Crossings behave the same way: 11 then 5,
straddling the baseline's 7.4 ± 2.61 from both sides.

So the honest reading is that quadrupling the switch length **reproduces the
baseline's ddG to 0.008 kcal/mol — and demonstrably nothing else.** The 2.42x
wall-time cost is the only effect that replicated.

This is precisely why no arm is judged on one of its two runs. Section 5w
recorded r14 as "all four moving the predicted way" and withheld the verdict;
had it been published then, this arm would have been written up as a clean
success on every axis, and half of that would have been an artefact of n=1. The
two runs agree beautifully on the one quantity with a small error bar (ddG) and
not at all on the two with large ones.

Note also where r13's own diagnostics point: its water reverse leg drifts
**−3.2 kJ/mol across the run (3.13σ, halves 3.0σ)** and 09m's verdict is the
same sentence it gave for r12 — *the end state was still relaxing; lengthen
`equil_ns`, not the switches*. Two runs tonight, on different edges and
different arms, have said the budget belongs in equilibration rather than in
switching. That is evidence for **A1**, not for B3/B4.

**Consequence for B3/B4:** on this edge, at this dissipation, 200 ps is not
worth 2.42x. The decision stays the user's, but it now has a measurement under
it rather than a tier table.

## 5z. Tier C cost: the A40 penalty grows with system size, so one multiplier will not do

`A_001__A_007:gaff2:r11` finished in **9h52m58s = 9.883 h** at **BAR −5.449**,
the first non-bridge C_heavy and the first C_heavy on an A40.

| | plan | measured | ratio |
|---|---|---|---|
| A_standard, syntax A40 (n=5) | 1.75 h | 2.351 ± 0.176 h | **1.34x** |
| C_heavy, syntax A40 (n=1) | 6.5 h | **9.883 h** | **1.52x** |
| C_heavy bridge, desktop 4090 (n=1) | 6.5 h | 6.726 h | 1.03x |

The ×1.3 reading predicted **8.45 h** and the run came in **17% above** it. On
one host, holding the GPU fixed, the penalty is **1.34x for A_standard and
1.52x for C_heavy** — it grows with system size, so section 5o's "A40 work needs
×1.3 per plan hour" is an A_standard figure that must not be carried to the
heavy tiers. For January's scoping, C_heavy on an A40 should be budgeted at
**1.5x plan**, with the caveat that this is one run.

One flag on the run itself: its water leg fails the KS Gaussianity test in one
of two directions, so BAR is the estimator to quote, as usual.

## 6a. B3/B4 decided — switch length is not the lever at either end of the range

Deciding B3 and B4 needed the dissipation of every leg on disk, not just the
arm that was tested. Across all **38 complex legs** with work files
(hysteresis, crossings, and the switch length each actually ran):

```
 hyst kJ cross  switch  edge
   87.05     0  200 ps  A_018__A_035 r2      <- C_heavy bridge, already at 200 ps
   80.05     0  200 ps  A_018__A_035 r11     <- same
   55.00     0   50 ps  A_019__A_046 r1      <- A_standard, worst-but-one overall
   54.87     3  200 ps  A_018__A_035 r12
   52.21     0   50 ps  A_029__A_033 r7
   ...
   19.71     5   50 ps  A_002__A_020 r1      <- the edge the 200 ps arm tested
   18.23     5  200 ps  A_002__A_020 r13
   11.24    11  200 ps  A_002__A_020 r14
```

Range **11.2 – 87.0 kJ/mol**, median **31.7**, and **18 of 38 legs cross zero
times**.

Two facts settle it, and the first is uncomfortable for section 5y.
**`A_002__A_020` — the edge the 200 ps arm was run on — is the lowest-dissipation
edge in the entire dataset.** Its nine legs occupy the bottom of the table at
11–20 kJ/mol against a median of 31.7. So §5y measured the one place where a
slower switch had least to offer, and "200 ps buys nothing" is established
*there* and not across the range.

What covers the other end is already on disk. **The C_heavy bridges run 200 ps
by plan, and they hold the two worst rows in the table** — 87.05 and 80.05
kJ/mol with zero crossings. So 200 ps is demonstrably **not sufficient** to give
a high-dissipation edge usable overlap. The confound must be stated: those
edges are at 200 ps *because* they are hard, so this is not a controlled
comparison and they might be worse still at 50 ps. It does not show 200 ps is
useless for them; it shows it does not solve them.

Taken together there is no point in the measured range where lengthening the
switch is the effective lever: nothing to gain at the low end, not enough to fix
the high end.

**B3 — keep 50 ps on tier A: yes.** The only controlled test put the cost at
**2.42x** for a ddG that matched to 0.008 kcal/mol. `production_plan.csv` needs
no edit; A_standard already carries 50 ps on 57 edges.

**B4 — do not set switch length from hysteresis: no.** The rule would escalate
exactly the edges that look like the bridges, and the bridges are already there
with the worst overlap in the set. But **B4's premise was right and stays
unaddressed**: the tier table does misassign. `A_019__A_046` sits in
`A_standard` at 50 ps with **55.0 kJ/mol and zero crossings**, dissipating like
a heavy edge while being given the shortest switches. What its hysteresis should
trigger is not a longer switch but **more equilibration (A1) and more
replicates** — and 09m said the same thing unprompted about both r12 and r13
last night: *lengthen `equil_ns`, not the switches*.

**Consequence for B2.** The 18 zero-crossing legs will carry large BAR error
bars whatever the switch length; by 09m's own calibration BAR stays honest that
far out but its error grows fast. January's budget for those edges belongs in
replicates, not in switch picoseconds.

## 6b. B1 VERDICT — the placement changes nothing detectable, controls nothing, and was tested on the worst possible edge

`A_018__A_035:gaff2:r3` finished in 425 min at **BAR −1.807 ± 0.518**,
completing the no-water arm. All five runs, with C1's final-frame occupancy
(`*` = within 1.6 Å, `>3.0 Å` = empty):

| run | arm | ddG | eq0 | eq1 |
|---|---|---|---|---|
| r1 | no water | −0.586 ± 0.474 | 1.47* | **5.93 empty** |
| r2 | no water | −2.087 ± 0.676 | 1.20* | **5.87 empty** |
| r3 | no water | −1.807 ± 0.518 | 2.16 | 1.38* |
| r11 | water placed | +1.632 ± 0.759 | 1.62 | **6.49 empty** |
| r12 | water placed | −0.774 ± 0.395 | 1.38* | 1.11* |

**The numbers.** No water: mean **−1.493**, SD 0.798 (n=3). Water placed: mean
**+0.429**, SD 1.701 (n=2). Difference **+1.922 ± 1.288 = 1.49σ** — not
resolvable. And the placement **more than doubled the replicate scatter**: SD
ratio **2.13x**.

**The placement does not control what it was for.** It was introduced because r1
showed the site occupied in eq0 and empty in eq1 — an occupancy mismatch between
the end states. With the water placed, r11 split anyway (6.49 Å in eq1).
Without it placed, bulk water entered the site in eq0 and left by eq1 in **two
of three** runs, and r3 avoided the split with no help at all. So C1's occupancy
is a sampling lottery either way, 2 of 3 against 1 of 2, and placing a molecule
there does not decide it.

**A hypothesis of mine, tested and dropped.** Section 5x recorded that ddG might
track whether the water *stayed* rather than whether it was placed, on the
strength of r12 sitting 0.19 from r1. With all five runs classified by
occupancy symmetry instead of by arm, it fails outright: the asymmetric group
(r1, r2, r11) spans **3.719 kcal/mol**, far more than its 0.943 separation from
the symmetric group. Two things were wrong with the original version — r1 turned
out to be the outlier of its own arm once r3 landed, so matching it was matching
noise; and r2 is asymmetric yet sits at −2.087, nowhere near r11's +1.632. The
pattern is withdrawn.

**Why this test could not have worked.** `A_018__A_035` holds the **two
worst-overlap legs in the entire dataset** — hysteresis 87.05 and 80.05 kJ/mol
with zero transitions crossing ΔG (§6a's table), against a median of 31.7. Its
own BAR error bars run 0.40–0.76 kcal/mol and its replicate scatter is set by
that dissipation, not by one water molecule. A 1–2 kcal/mol effect is under the
noise floor here by construction. Choosing a C_heavy charge bridge for a
sensitivity test was the error; it was picked because the C1 site matters most
there, which is a reason to care about the answer and not a reason to measure
it there.

**Verdict: this test cannot answer B1.** What it does establish is narrower and
still useful — the placement bought no measurable accuracy, cost over twice the
replicate scatter, and failed to control site occupancy. On that evidence the
default stays **"leave it out and say so in the write-up"**, not because
placement is proven wrong but because nothing recommends it. If B1 matters for
the submission, the re-test is: a **low-dissipation edge** (`A_002__A_020`, 11–20
kJ/mol, 5–11 crossings), **three replicates per arm**, and **`--keep-raw`** so
occupancy is counted over frames rather than at one, with the outcome
pre-registered as occupancy-conditioned ddG.

---

## 6c. Gapsys et al. 2020 (Chem Sci 11, 1140) — the reference protocol, read from the methods (2026-12-24)

The paper's own text, not the abstract. §5x onwards referred to it as unconfirmed;
it is now confirmed, and the answer changes one open question.

**Their non-equilibrium TI protocol, per leg (complex and water alike):**

| item | Gapsys 2020 | ours (A_standard) |
|---|---|---|
| box | dodecahedron, ≥1.5 nm to walls | dodecahedron, `-d 1.5` |
| water | TIP3P | TIP3P |
| ions | Na/Cl, neutral + 150 mM | `-neutral -conc 0.15` |
| protein FF | Amber99sb\*ILDN / CHARMM36m | amber14sbmut (ff14SB) |
| ligand FF | GAFF 2.1 + AM1-BCC / CGenFF 3.0.1 | GAFF2 + AM1-BCC / OpenFF 2.3.0 + AM1-BCC-ELF10 |
| pre-equilibration | EM, then **10 ps NVT** at 298 K | EM, then straight to NPT with `gen-vel = yes` |
| equilibrium production | **6 ns** NPT, 298 K, 1 bar | 6 ns NPT, 298.15 K, 1 bar |
| frames discarded | **first 2 ns (33%)** | **first ~1.26 ns (21%)** |
| snapshots per state | **80**, equidistant over the last 4 ns | 80, equidistant over the last 4.74 ns |
| switch length | **50 ps** | 50 ps |
| ns per ΔG per leg | 6+6+80×2×0.05 = **20 ns** | 20 ns |
| replicas | **3** → 60 ns per ΔG | 3 |
| force fields combined | 2 → 2×60 ns per ΔΔG | 2 |
| thermostat | V-rescale, τ = 0.1 ps | V-rescale, τ = 0.1 ps |
| barostat | **Parrinello–Rahman**, τ = 5 ps | **C-rescale**, τ = 5 ps |
| constraints | **all bonds** (LINCS) | **h-bonds** (LINCS), dt 0.002 |
| PME | rcoul 1.1, grid 0.12, ewald-rtol 1e-5 | identical (rtol = GROMACS default 1e-5) |
| vdW | switched 1.0→1.1, DispCorr EnerPres | identical |
| soft core | modified (Gapsys 2012, ref 18) | Beutler, pmx defaults α 0.3, p 1, σ 0.25, sc-coul yes |
| estimator | Crooks + Shirts ML (=BAR), bootstrap errors | BAR (pmx), bootstrap |

**A_standard is their protocol, parameter for parameter**, on every number that
sets the sampling: 6 ns, 80 snapshots, 50 ps, 3 replicas, 2 force fields,
20 ns/ΔG. It was not derived independently and then found to agree; it is the
same protocol. B_extended and C_heavy are our own escalations above it.

**Four deviations, all deliberate or defensible, none a sampling change:**
1. *C-rescale instead of Parrinello–Rahman.* Ours is the GROMACS-2025
   recommendation and samples a correct NPT ensemble; PR is known to oscillate.
   Not a regression.
2. *h-bonds instead of all-bonds.* At dt = 2 fs both are standard. Ours is the
   more conservative of the two.
3. *ff14SB and OpenFF 2.3.0* instead of Amber99sb\*ILDN and CGenFF — both newer.
4. *No 10 ps NVT stage.* We go from the minimised structure straight into NPT
   with generated velocities. See below.

**The finding that matters, and it is free.** Their 6 ns discards the first 2 ns
(33%) before taking snapshots. Ours discards 21% — `09b.equilibrate` sets
`nstframe = int(nsteps*0.8)//n_frames` and `extract_frames` keeps the last
`n_frames`, which for 6 ns / 80 frames gives frames at 1.26–6.0 ns. So our
relaxation allowance is **0.74 ns shorter than the reference**, and we also skip
their 10 ps NVT stage, so our trajectory starts colder and has *more* to settle
in *less* time. 09m said "lengthen `equil_ns`, not the switches" of both r12 and
r13. Raising the discard fraction from 20% to 33% delivers part of that at
**zero GPU cost** — the same 6 ns run, frames taken later. It is a one-line
change in `09b` and it does not touch any simulation parameter.
That makes it a separate, cheaper option alongside raising `equil_ns` itself,
and it should be decided alongside it rather than folded into it.

**Their own evidence on sampling length, which cuts against doubling `equil_ns`:**
- Discarding half the simulation time (3 replicas × 10 ns instead of 20 ns):
  GAFF AUE 4.03 ± 0.16 vs 3.88 ± 0.15 kJ/mol, correlation 0.59 vs 0.61.
  A 0.15 kJ/mol penalty for halving the cost.
- "Increasing the simulation time invested to obtain a ΔΔG estimate has only a
  marginal effect on the results, given the time scales considered (at least
  60 ns per ΔG)."
- "Even the shorter investigated sampling times are sufficient to explore the
  local minima in the vicinity of the starting structure."

So on a 482-perturbation benchmark, 6 → 12 ns buys very little **on average**.
That is not the same claim as "it buys nothing on a high-dissipation edge", which
is where our own evidence points, and the paper does not test that split. It does
say the opposite about precision: non-equilibrium ΔΔG carries 2.36 kJ/mol average
uncertainty against FEP+'s 0.57, and they name "longer simulations or an enhanced
sampling approach" as the compelling direction for closing it.

**A caveat on our consensus that the paper does not cover.** Their consensus
worked *because* GAFF and CGenFF disagreed: in 33% of cases the two force fields
erred in **opposite** directions, and that is the stated precondition for
averaging to help. Their two arms differ in protein force field, ligand force
field **and charge model** (AM1-BCC vs CGenFF charges). Our two arms are GAFF2 +
AM1-BCC and OpenFF 2.3.0 + AM1-BCC-ELF10, on the **same** protein force field and
the **same** water model, with charge models from the same family. The two
estimates are therefore more correlated than theirs, and the consensus gain we
inherit from their numbers may not transfer at full size. This is measurable on
our own data — the opposite-direction fraction across finished edges — and should
be measured before the consensus is relied on in the submission. Not a blocker;
an unverified inheritance.

---

## 6d. What the literature says about our zero-overlap legs (2026-12-24)

Three literature searches, run because the user asked whether this is a problem
others have already met. It is, and the answer changes our plan.

### The number that reframes everything

Jarzynski, PRE 73, 046105 (2006), §III: the number of realizations needed for
convergence grows **exponentially in the dissipated work**, N_c^F ~ exp(βW̄_d^R).
At our median complex-leg dissipation of 32 kJ/mol, βW ≈ 12.9, so N ≈ 4×10^5
transitions. At our worst, 87 kJ/mol, N ≈ 10^15. We run 80.

**Scope limit, stated because it matters:** that law is derived for the
exponential average (Jarzynski/EXP), *not* for BAR. Jarzynski says in the same
section that deriving the analogue for BAR "would be useful" — and no later
paper supplies it. Shirts & Pande, JCP 122, 144107 (2005), show BAR extracts far
more from fast, far-from-equilibrium work than EXP can. So the 10^5 figure is
**not** our requirement; it is the scale of the problem BAR is being asked to
beat, and by how much is an open question in the field. The nearest published
substitutes are overlap-indexed, not dissipation-indexed: Hahn & Then's
N ≳ 1/overlap-area ("may be one or more orders of magnitude larger"), and
Reinhardt & Grubmüller's inverse power law n = b·Ω^(−a).

### Our 50→200 ps null result was a published result

We spent 2.42× wall time re-deriving it. Three independent scans:
- Goette & Grubmüller, JCC 30, 447 (2009): τ scanned at 1, 5, 10, 25, 50, 80,
  100, 128, 160, 200 ps; all NEQ estimators converge **above ~80 ps**.
- Aldeghi, Gapsys & de Groot, ACS Cent Sci 4, 1708 (2018): **no accuracy benefit
  beyond 80 ps**.
- Wan, Bhati & Coveney, JCTC 19, 7846 (2023), 58 BACE pairs, 50 ps → 2 ns:
  MUE/RMSE flat at 0.83/1.09, 0.86/1.12, 0.85/1.08, 0.85/1.11, 0.84/1.09,
  0.87/1.12 kcal/mol.

And the decisive one for us: Wan's BACE_scaff went 250 ps → 2 ns, an 8×
lengthening. ΔG improved (MUE 3.03 → 2.01 kcal/mol) but **"the overlap between
the two distributions does not manifest a significant increase"**. JNK1's overlap
coefficient spanned 0.03–0.94 at 250 ps and 0.01–0.96 at 2 ns: unchanged.

**Longer switches do not restore overlap.** That is published, measured, and it
is what we saw.

### What does restore overlap: splitting the path

Wu & Kofke, JCP 123, 084109 (2005): "Stages should always be constructed such
that work is performed only into a system that has a phase-space subset relation
with the starting system. Thus **multiple stages are required** if the systems of
interest are not such that one forms a phase-space subset with the other."
Pohorille, Jarzynski & Chipot, JPCB 114, 10235 (2010): "**stratifying the
reaction pathway**... offer significant gains." Goette & Grubmüller's own remedy
for their larger perturbations was a 3-step chain (charges off / vdW / charges
on), which halved the cost at equal accuracy. Schöller et al. 2023 tested three
λ schedules and found **"None of the protocols tested consistently improved the
results"** — what worked was changing the *path*, a hybrid-charge intermediate.

For ligand pairs rather than charge states, the equivalent is inserting an
intermediate ligand: PairMap (Furui 2025) reports MAE 0.93 vs 1.70 kcal/mol
against conventional intermediate insertion on nine hard Wang-set compounds.

### Three things we have been doing that the literature does not support

1. **Our crossing count has no published basis.** No paper counts crossings or
   sets a crossing threshold; this appears to be a genuine gap. The published
   diagnostics are overlap-based: Wu & Kofke's relative entropies, Klimovich,
   Shirts & Mobley's overlap-matrix rule (below **0.03** is "a caution sign"),
   Wang, Mei & Ryde's Π > 0.5. We should report a published measure alongside
   our own, not instead of our own.
2. **Our 09m calibration table is optimistic, by construction.** It drew
   Crooks-consistent **Gaussian** work values, and found BAR's stated error
   conservative at high dissipation. Klimovich et al. say the opposite for real
   systems: at low overlap "FEP-based methods tend to **underestimate the
   variance**... the free energy estimate itself will likely be substantially
   incorrect, perhaps by far more than the estimated variance." The difference is
   Gaussianity, which is exactly what our worst legs do not have. **The
   calibration does not bound the real case and must stop being quoted as if it
   does.** Reinhardt & Grubmüller, PRE 104, 054133 (2021) put it generally:
   "BAR and VI are suboptimal and **established uncertainty estimates are
   inaccurate**", with BAR remaining suboptimal even at n > 1000 when Ω < 10^-3.
3. **Dissipation is the wrong target.** Beyer et al. (arXiv 2026) reduce
   Jarzynski MSE by >10× with optimal intermediates while noting those
   intermediates "need not dissipate less work", and that "minimizing dissipation
   does not guarantee faster convergence". W_diss is a proxy. Overlap is closer
   to the objective; the objective itself is the error on ΔΔG.

### One thing we do that the literature does support

09m's drift test — comparing work values against position in the trajectory — has
a published analogue. Schöller et al., JPCB 126, 2798 (2022) analyse work values
"in a quasi-time-series-like manner" to detect poor convergence, and add PCA to
catch conformational differences between end states. Caveat from Klimovich et
al.: such plots "will not discriminate between discrepancies caused by
unequilibrated data and those caused by an unconverged free energy estimate."

### Where the field has no answer

- **Equilibrium end-state length.** Aldeghi 2018, 134 mutations, 1–10 ns scanned:
  "Surprisingly, on average, we did not see a strong association between the
  length of the equilibrium trajectories and the accuracy or precision." Wan 2023:
  10 ns rule of thumb, changes plateau past 5 ns, and explicitly contradicts
  Aldeghi. Same estimator family, same decade, opposite conclusions, unreconciled.
  **We should not spend on a question the field has not settled.**
- **Switch length recommendation.** 50 ps (pmx), 80 ps (Aldeghi), 250 ps (Wan).
  Wan calls the state of guidance "a rather bewildering set of differing if not
  wholly inconsistent recommendations."
- **Transitions needed as a function of dissipation, for BAR.** Unsolved, named
  as such by Jarzynski and not since supplied.

### Where the field does agree, across independent groups

**Replicate count is the dominant lever**, ahead of trajectory length:
- Wan 2023: going from 1 to 2 replicas moves ΔG by **0.38 kcal/mol** on average
  (0.07 JNK1 → 1.31 BACE_scaff); 5→6 moves it 0.19. Two independent NEQ
  calculations of one system "can vary by up to 10 kcal/mol".
- Vassaux et al., JCTC 2021: without ensemble averaging the prediction is **5×
  more uncertain**.
- Pushkaran et al. 2025, an independent group: 25 × 10 ns reproduced 25 × 100 ns;
  "reproducibility and accuracy depend more on the number of replicas than on the
  simulation length."
- Aldeghi 2018 reaches it by another route: √N scaling of repeats beats tuning
  the other three knobs. Their variance split: about **half** the reproducibility
  RMSD comes from the non-equilibrium part, so "it is reasonable to invest
  approximately equal computation effort in the equilibrium and non-equilibrium
  parts."

**Transition count has a knee near 100.** Aldeghi: "precision and accuracy
improved quickly from 10 to 100 nonequilibrium trajectories, after which further
improvements came at a higher cost." Wan uses 100. We use 80.

### Consequences for our plan

1. `equil_ns` stays at 6. The field is divided; spending there buys a contested
   benefit. **A1 should close as "no change", on the literature, not on our own
   single-arm tests.**
2. Replicates 3 → 5 is the best-supported reallocation available to us.
3. Transitions 80 → 100 puts us at the knee both scans identify.
4. Switch length: leave at 50 ps **pending a crash-rate measurement**. Wan's only
   non-flat metric was crashed runs: **0.8 / 1.8 / 5.5 %** at 250 / 100 / 50 ps,
   up to 20.5 % in some systems. Our own crashes traced to the state-B
   minimisation bug, fixed 2026-12-24 (commit c0139b3). Measure the rate after
   the fix before paying 2× for switches.
5. The 18 zero-overlap legs are **not a resource-allocation problem**. Lengthening
   does not restore overlap; splitting the path does. The charge bridges have a
   named, published remedy (3-step decharge / vdW / recharge). This is a campaign
   design question, not a parameter.
6. Report a published overlap measure, not only our crossing count, and stop
   quoting the Gaussian calibration as a bound.

---

## 6e. The overlap coefficient: same definition as Wan 2023, an unstated estimator, and a gate that would have failed every run (2026-12-24)

The automation policy's first draft (`notes/05_decisions_and_automation.md` P2)
passed an edge at overlap ≥ 0.50 and failed it below 0.10, citing Wan, Bhati &
Coveney, JCTC 19, 7846 (2023). Before those numbers were approved they were
checked two ways: against the paper's full text (PMC10653111, open access,
doi 10.1021/acs.jctc.3c00842), and against our own 80 finished legs.

### Is their overlap the quantity we compute? Yes.

> "we define an overlap coefficient as the area of intersection of the two
> probability density functions"

> "The overlap is calculated as the intersection of the areas under the
> probability distribution functions of the forward and reverse work values
> from the complex simulations." (Figure 4 caption)

Work distributions, forward against reverse — not the λ-window overlap matrix.
`09m`'s `overlap()` computes the same area. One difference: they use the
complex leg only; we take the smaller of the two legs. On our data the complex
leg is the smaller in 37 of 40 runs, and the three exceptions are all the
charge bridge `A_018__A_035`, so the two agree in practice.

### Are the units the same? It does not matter.

They work in kcal/mol, we in kJ/mol. The coefficient is dimensionless and
invariant under a linear rescaling of the axis. Measured rather than assumed:
dividing our work values by 4.184 and recomputing moves the 60-bin value from
0.487 to 0.488 on one leg and not at all on the other four tried.

### What is not the same: the estimator, which they do not state.

Their full text contains no "histogram", no "bins", no "kernel", no "density
estimate". The definition is given; how the area was computed from 100 work
values is not. That matters, because a histogram overlap depends on the bin
count, in one direction only:

| leg | 20 bins | 60 bins (`09m`) | 120 bins | fitted normals |
|---|---|---|---|---|
| `A_002__A_020` r1 water | 0.525 | 0.487 | 0.363 | 0.506 |
| `A_002__A_020` r1 complex | 0.150 | 0.125 | 0.100 | 0.182 |
| `A_020__A_050` r6 complex | 0.112 | 0.075 | 0.050 | 0.147 |
| `A_002__A_050` r1 complex | 0.012 | **0.000** | 0.000 | 0.016 |

Fine bins leave cells where only one direction happens to have a sample, and
each contributes zero. **The histogram estimate is biased downwards, and most
strongly at low overlap — where the decision is.** Over the 68 legs whose
histogram value is not zero, the KDE estimate is a median **1.43×** the
histogram's and the fitted-normal estimate **1.28×**. Of the 12 legs at exactly 0.000 by histogram, **6 exceed 0.01 by
KDE**. "Zero overlap" in this project has mostly meant sparse, not disjoint.

So `09m` now reports three estimates (`coefficient`, `coefficient_kde`,
`coefficient_gauss`). The 60-bin value is kept unchanged, so every number
written before today still means what it said.

### What the paper actually recommends about low overlap

Their outcome classes, confirmed as recorded in §6d: zero overlap, 19 of 30
pairs (63.3 %) worse than 2 kcal/mol; between 0 and 0.5, 53 of 279 (19.0 %);
above 0.5, 5 of 194 (2.6 %). But the sentences that follow are these:

> "The BAR implementation of CHARMM employs a ≥1% overlap as a guideline for
> generating free energy predictions. However, our analysis in Figure 4a
> indicates that the absence of overlap does not lead to an abrupt increase in
> the inaccuracy of predicted binding free energy differences. Therefore, we
> would recommend that a warning message be issued instead of rejecting the
> free energy estimate when the overlap is low or absent."

The draft rejected below 0.10. The paper it cited says: warn, do not reject —
and the only numerical floor it mentions is CHARMM's 0.01, a tenth of ours.
I had also written that no published number existed for the lower line. One
did, in the paper I was citing.

### What the draft gate would have done to our own runs

Applied as drafted (60-bin histogram, smaller of the two legs) to the 40 runs
with both legs on disk: **0 pass, 12 marginal, 16 fail, 12 hard-fail.** Every
edge would have climbed the ladder. A gate that fails everything separates
nothing.

And it would have failed the wrong edges. `A_002__A_020` scores 0.087–0.312, in
the draft's fail-to-marginal band, in all 12 of its gaff2 replicates on disk;
it is also the most reproducible edge we have, ΔΔG −0.667 kcal/mol with a
replicate SD of 0.180 over its 10 runs at 50 ps. `A_020__A_050`, in the same
band, has a replicate SD of 1.888 over 6. Overlap in this range has not told
the two apart.

Under the revision — a warning where all three estimates fall below 0.01 — the
same 40 runs give **0 above 0.50, 35 between, 5 warned**; 5 of 80 legs.

### Why our overlaps sit below theirs

Their recommended protocol: 5 × 10 ns end-state sampling, 100 transitions of
**250 ps**. Ours: 6 ns, 100 transitions of **50 ps**. A fivefold shorter switch
dissipates more and overlaps less; none of our 40 runs reaches their upper
class. Their percentages therefore transfer as a direction, not as numbers.
This does not reopen the switch-length decision (§6a): their own BACE_scaff
went 250 ps → 2 ns and "the overlap between the two distributions does not
manifest a significant increase", and for 50 ps the cost they report is the
crash rate (5.5 %, up to 20.5 % in some systems), which is the thing §6d item 4
already says to measure.

### Also confirmed from the full text, for the replicate rule

"For general practice, we recommend a choice of five replicas for the
equilibrium simulations at the end points." Our floor 3 / cap 5 stands.
Two differences are recorded rather than changed: their convergence figure for
the hardest system is a change below **0.42** kcal/mol per added replica,
against our 0.20 (which is their 5 → 6 average, 0.19); and they estimate that
change by bootstrap over 100,000 resamples of 20 runs, where we take the plain
difference of consecutive running means.

### Consequences

1. P2 is a warning, not a gate; the line is 0.01; three estimates, all of which
   must agree. `OVERLAP_WARN` in `09m` carries the number.
2. With no "failed" verdict from P2, the ladder (P3) is entered on an outcome
   failure — a cycle-closure suspect (P5) or an edge unconverged at the cap
   (P4) — and the overlap label only chooses the rung. That entry rule is new,
   it is ours, and the user approved it on 2026-12-24, at which point the policy
   came into force.
3. `09m`'s low-crossing message no longer says "a slower switch is the knob".
   It contradicted §6d.

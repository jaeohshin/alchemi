# 08 — The rules that are still unwritten

**Draft, 2026-12-23. Nothing here is adopted.** These are the decisions that no
amount of further GPU time will make for us: they are rules about how the
numbers are read, and they have to be written down *before* the numbers exist,
or we will be choosing them to suit the answer. Each section states what is
measured, what the rule would be, and what it costs to be wrong.

Rules 1–4 cost no GPU time. Rule 0 does, and it is the one that cannot be
deferred.

---

## 0. Crystallographic waters — decide before the production campaign, not after

**The state of it.** `notes/01` records that the supplied structure contains
**zero** `HOH`: the waters were already stripped before we received it. So
"restoring crystallographic waters" is not a protocol parameter we can toggle —
it means importing waters from an external crystal structure and deciding which
of them to keep. That is a change of **input**, not of method.

**Why it is first.** Every other open item in this file can be settled after the
campaign has run. This one cannot. Adding a buried water changes the
equilibrated complex, so a network built without them and a network built with
them are two different measurements that cannot be pooled. If it is going to
happen, it happens before the 108 edges are launched.

**Draft rule: do not restore them, and say so.** Grounds, in order:

1. The pilot MD already answered the question that matters. `notes/04`:
   `A_027 (+2)` reproduces **every** crystallographic contact at 0.84 Å ligand
   RMSD with 96–100 % H-bond occupancy, with no crystal waters present. If a
   buried water were structurally load-bearing in this site, that is where it
   would have shown.
2. RBFE is a **difference**. A water that is present in both end states and
   not displaced by the perturbation contributes to both ΔG and cancels. The
   waters that would matter are the ones a particular R-group displaces, and
   identifying those requires knowing which they are — which is the thing we do
   not have.
3. The cost of being wrong is bounded and one-directional: a displaced-water
   edge comes out with a poor overlap or a large replicate spread, which the
   QC flags and rule 2 already catch. The cost of guessing wrongly in the other
   direction — placing a water that is not really there — is a systematic error
   with no diagnostic at all.

**What this commits us to.** Declaring it under the method disclosure as an
explicit choice rather than an omission, and accepting that an edge whose
R-group reaches into a buried-water pocket may be systematically wrong by an
amount we cannot bound. **This is the weakest of the five rules here** and the
one most worth a second opinion.

> **Superseded in part, 2026-12-23 — see `notes/09`.** A PDB survey and a
> measurement on our own runs replaced most of the argument above with numbers.
> There is **no DENV ligand complex in the PDB to copy waters from**, so the
> option this rule was weighing never existed. For the pocket the draft stands,
> now measured: the S1 and catalytic waters are displaced by the ligand and the
> S2 bridge is filled by bulk solvent in 11 of 12 frames.
>
> But one conserved water at 0% SASA sits ~7 Å *below* the S1 floor, outside the
> 6 Å radius `09r` searched, and it is **occupied in one end state and empty in
> the other in 3 of 6 edges** — read over whole trajectories, not snapshots.
> That is now a separate open item with its own three options in `notes/09` §5,
> and it is the part of rule 0 that is not settled.

> **Amended again, 2026-12-23 evening — the literature answer is in `notes/09`
> §6, and it adds a fourth option and removes one argument.**
>
> Ground 1 above (the pilot reproduced every contact without waters) is **not
> evidence that waters are unnecessary**, and should stop being cited as such.
> Ge et al. 2022 measured that plain MD rehydrates only 6 of 10 buried sites
> with **70–700 ns** blocks, so a 6 ns run reproducing the *contacts* says
> nothing about whether the *water* would be there — the site simply never gets
> the chance to fill or empty. Our own C1 trace is that failure mode: one entry
> at 0.2 ns across four trajectories, zero exits, occupancy then frozen.
>
> Ground 2 (a water present in both end states cancels) **survives, and is now
> the best-supported part of the rule** — but by assembly, not by any paper
> saying it. Stripping all waters costs ~0.5 kcal/mol AUE across generic
> congeneric edges (Behera 2025, our exact stack); edges where one ligand
> displaces a buried water cost 2–20 kcal/mol with sign inversions. An order of
> magnitude, and it is the asymmetric case that carries it.
>
> **The fourth option, which nobody here had listed:** place the waters with a
> tool built for it. `gmx solvate` reproduces 29 ± 16% of binding-site crystal
> water positions; SOLVATE/WarPP/WaterDock reach 60–75%, and Behera et al. —
> the reference group, on our engine — **recommend SOLVATE by name**, with
> *"slightly better accuracy observed without crystal water"*. It needs no
> crystal complex, which matters because we have none.
>
> **And the hard condition on any restoration**, from Ben-Shalom et al. 2020:
> one water set, placed identically in both end states of **every** edge.
> Per-ligand restoration raised hysteresis 7-fold there with no accuracy gain.
>
> So "leave it and say nothing" is no longer merely the weakest option — it is
> **measurably wrong**, because our own occupancy is already inconsistent inside
> single edges and the tool that produced it is documented at 29%.

---

## 1. Mixed-tier triangles — 17 of 36

**Measured, from `production_plan.csv` and the edge table.** 55 species,
108 edges, the graph is **connected**, and there are **36 triangles**:

| tiers in the triangle | count |
|---|---|
| A only | 18 |
| A + B | 8 |
| A + C | 4 |
| B + C | 3 |
| A + B + C | 2 |
| B only | 1 |
| **pure / mixed** | **19 / 17** |

Tiers differ in sampling, not in physics: A = 80 × 50 ps, 6 ns equilibration;
B = 100 × 100 ps, 6 ns; C = 120 × 200 ps, 12 ns.

**Draft rule, in three parts.**

**(a) A mixed triangle is a valid closure test and is not excluded.** A closure
is the sum of three ΔΔG with independent errors. Tier changes the *precision*
of each term — already carried by its error bar — and possibly its *bias*, but
not the validity of the sum. There is no sound reason to throw away 17 of 36
tests, and doing so would leave the B and C tiers almost unchecked: only
**1 triangle is pure B and none is pure C**, so excluding mixed triangles would
mean tier C is never closure-tested at all.

**(b) Do not vary the closure threshold by tier.** Read every closure against
its own propagated error, as now. A tier-specific threshold would be a second,
hidden knob doing the same job the error bar already does.

**(c) Group the closures by tier multiset and report them that way.** This is
the part that is currently missing. If the 18 pure-A closures are centred on
zero and the 4 A+C closures are not, that is evidence the tier assignment is
doing something real, and it is evidence we get for free from runs we are doing
anyway. Reporting one aggregate "N of 36 close" throws that away.

**The correction this rule forces.** **36 triangles are not 36 independent
tests.** The graph's cycle rank is `E - V + 1 = 108 - 55 + 1 = **54**`
independent cycles, but the 36 triangles overlap: two nodes have degree 10 and
concentrate many of them, while four nodes have degree 2 and sit in none. Any
statement of the form "N of 36 triangles close" must say alongside it how many
distinct edges those N triangles rest on, or it will read as more evidence than
it is.

---

## 2. When is an edge excluded?

**The governing principle, which decides most of the cases by itself: an edge
is never excluded on the strength of its value.** Only on the strength of
whether it produced a valid measurement. Excluding an edge because its ΔΔG is
surprising is how a network is tuned into agreement with itself, and the
network's whole purpose is to be an independent check.

A second principle follows from the error-bar measurement: **an edge is never
excluded for being imprecise.** The MLE already down-weights a wide error bar.
Dropping it as well counts the same penalty twice.

**Draft rule — three responses, in order of severity.**

**(a) Not a measurement → excluded.** Exactly three conditions, all mechanical:

1. the run did not finish, or `assert_protocol` refused it;
2. **overlap crossing < 2** (09m): fewer than two transitions in either
   direction cross dG. BAR's error bar stays honest this far out but becomes
   *uninformative* rather than wrong, so the edge carries no information to
   exclude;
3. the edge lands on a microstate that the chosen weighting has set to zero —
   the 9 species edges on `A_027_q1` and `A_052_q2`. These are not excluded
   from the **MLE**, which needs them to place the microstate; they are
   excluded from being quoted as a molecule-level ΔΔG. `09p` already does
   this; the rule is to keep it and report the count.

Nothing else excludes. In particular a Jarzynski top-term weight > 0.9, a
failed KS test, or a work-width ratio outside 0.5–2.0 all invalidate **CGI and
JARZ only**; BAR assumes the Crooks relation and is unaffected. Those flags
change which estimator we quote, not which edges we keep.

**(b) A measurement with an understated error → kept, inflated.** Measured on
the only edge with enough replicates (`A_002__A_020`, 6 runs): replicate
**SD 0.207** against a mean reported BAR error of **0.170** — the reported error
understates run-to-run spread by a factor of **1.22**. Draft rule: quote
`max(reported_err, replicate_SD / sqrt(n))`, and where `n = 1` multiply the
reported error by the measured **1.22**. Written as a rule and applied by
script, not edge by edge. If more replicated edges change the factor, the
factor changes — the rule does not.

**(c) A degree-2 node's edge is re-run, never dropped.** Four nodes have
degree 2: **`A_026`, `A_040`, `A_053_R`, `A_053_S`**. Dropping one of their
edges leaves the node hanging on a single edge — still connected, so the MLE
still places it, but with **no cycle through it and therefore no closure check
at all**. Rule: for these four, a failing edge is re-run; if it cannot be made
to work, a replacement edge is added from the candidate list. Leaving one of
the 50 compounds resting on one unvalidated edge is a worse outcome than
spending another 3 GPU-hours.

**Pre-registration.** This rule is written now, before the 108 edges run, and
goes into the method disclosure as written. Changing it after seeing the
numbers is allowed only if the change is stated as such.

---

## 3. `--network-ddg` — draft choice: `measured`

**The choice.** 108 species edges collapse to 99 distinct molecule pairs; 7
pairs carry two species edges each (always a racemate: R and S each have their
own edge to the partner), and the submission rejects a duplicated pair. So the
two edges must be combined, and there are two ways:

- `measured` — the inverse-variance mean of the species edges.
- `from-mle` — the difference of the two combined per-molecule ΔG.

**Draft: `measured`.** Three reasons:

1. **`from-mle` is circular.** Its error is a propagation of two MLE *absolute*
   uncertainties, and a reader who re-derives their own MLE from our ΔΔG file
   would be feeding our MLE output back into theirs. `measured` reports the
   numbers we actually computed, which is what that reader needs.
2. **`from-mle` adds no information.** It agrees with `predictions.csv` by
   construction — which is exactly why the ΔΔG file would then carry nothing
   `predictions.csv` does not already carry.
3. **`measured`'s approximation is bounded and we can measure it.** A
   molecule's ΔG is a Boltzmann combination, and the difference of two
   combinations equals the weighted mean of the species ΔΔG only when the two
   enantiomers' ΔG agree. For the 7 racemate pairs we will *have* both
   enantiomers' numbers, so the size of that approximation is a quantity we can
   report rather than an assumption we have to make.

**Attached conditions.**

- Report the `measured` vs `from-mle` gap for every pair regardless of the
  choice. `09p` already computes and prints it; the rule is that it goes in the
  disclosure, not just the console. On synthetic data the gap reached
  **2.6 kcal/mol** on the microstate edges, so it is not a formality.
- Report the count of pairs that **fell back** to the molecule-level difference
  because a species on one end carried zero weight.
- This choice is not independent of the microstate weighting (§4): under
  `--microstates dominant` the 9 zero-weight edges fall back anyway. Decide §4
  first.

---

## 4. `A_052` protonation — draft: option 3, with a pre-registered fallback

**The problem, from `notes/07` §5(d).** `A_027` and its sub-series sit at
pKa 8.5–9.3, so the minor state is under 10 % and taking the dominant
microstate loses ~0.06 kcal/mol. **`A_052` sits at 6.8–7.5**, which at pH 7.5
puts the protonated fraction anywhere in **0.17–0.50** — a factor of three, i.e.
up to ~0.6 kcal/mol on that one compound.

**Draft rule.**

1. **Get a pKa prediction from a tool built for it**, and register the tool and
   its version in the method disclosure *before* the number is used. This costs
   no GPU time and is the only option that is not a guess.
2. **Pre-register the fallback now, because the prediction may not help.** If
   the predicted pKa lands inside 6.8–7.5 we are no better off than today. In
   that case: report `A_052` under its dominant microstate and add **±0.6
   kcal/mol** as a stated systematic, in quadrature, on that compound alone,
   declared in the disclosure. A bounded and stated error on 1 of 50 compounds
   is an honest outcome; an arbitrary 50/50 weight dressed as a calculation is
   not.
3. Either way the two protonation bridges (`A_027_q1__A_027`,
   `A_052__A_052_q2`) stay. If the minor state turns out to be negligible they
   are consistency checks rather than components of the answer, which is still
   worth their cost — they are 2 of the **4 edges that carry the entire +1/+2
   offset** for the 6 species at +2.

---

## What is NOT in this file

Two things that look like rules but are decisions about scope, and belong to
the campaign plan rather than here:

- **How many replicates, and one force field or two**, for 2027-01-15. This
  needs the tier B/C cost, which is **not yet measured** — see the note below.
- **Whether `--minimise-end-states` becomes the protocol**, and whether the 12
  finished runs are re-run. Registered in `notes/07` §5d; waiting on array
  `502721`.

**A measurement that has to be redone before the cost question can be
answered.** The only finished C_heavy edge, `A_018__A_035`, reports
`total_wall_hours = 2.655`, which would make tier C only 1.25× tier A instead of
the planned 3.7×. **That number is an artefact.** Its per-leg breakdown shows
the complex leg at **0.009 h** — 32 seconds — because that leg was *reused*
across four driver restarts and its wall time was never accumulated. The work
files are complete (120 forward, 120 reverse) so the **result** is sound; the
**cost** was never measured. Tier B has no data point at all. So tier B/C cost
recalibration is wide open, and `total_wall_hours` must not be used as a cost
estimate unless the run is known to have started from nothing.

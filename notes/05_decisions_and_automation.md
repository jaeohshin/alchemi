# Decisions and automation

*What a human still decides, and what the pipeline decides alone.*

**POLICY IN FORCE since 2026-12-24** — section 11 below.

Merged 2026-12-24 from `08_open_rules_draft.md`, `10_decisions_pending.md`, `11_automation_policy.md`; content unchanged.

1. open rules draft
2. decisions pending
3. automation policy

---

## 08 — The rules that are still unwritten

**Draft, 2026-12-23. Nothing here is adopted.** These are the decisions that no
amount of further GPU time will make for us: they are rules about how the
numbers are read, and they have to be written down *before* the numbers exist,
or we will be choosing them to suit the answer. Each section states what is
measured, what the rule would be, and what it costs to be wrong.

Rules 1–4 cost no GPU time. Rule 0 does, and it is the one that cannot be
deferred.

---

### 0. Crystallographic waters — decide before the production campaign, not after

**The state of it.** `notes/01_system_and_setup.md` records that the supplied structure contains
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

1. The pilot MD already answered the question that matters. `notes/01_system_and_setup.md`:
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

> **Superseded in part, 2026-12-23 — see `notes/01_system_and_setup.md`.** A PDB survey and a
> measurement on our own runs replaced most of the argument above with numbers.
> There is **no DENV ligand complex in the PDB to copy waters from**, so the
> option this rule was weighing never existed. For the pocket the draft stands,
> now measured: the S1 and catalytic waters are displaced by the ligand and the
> S2 bridge is filled by bulk solvent in 11 of 12 frames.
>
> But one conserved water at 0% SASA sits ~7 Å *below* the S1 floor, outside the
> 6 Å radius `09r` searched, and it is **occupied in one end state and empty in
> the other in 3 of 6 edges** — read over whole trajectories, not snapshots.
> That is now a separate open item with its own three options in `notes/01_system_and_setup.md` §5,
> and it is the part of rule 0 that is not settled.

> **Amended again, 2026-12-23 evening — the literature answer is in `notes/01_system_and_setup.md`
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

### 1. Mixed-tier triangles — 17 of 36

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

### 2. When is an edge excluded?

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

### 3. `--network-ddg` — draft choice: `measured`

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

### 4. `A_052` protonation — draft: option 3, with a pre-registered fallback

**The problem, from `notes/04_evidence_and_verdicts.md` §5(d).** `A_027` and its sub-series sit at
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

### What is NOT in this file

Two things that look like rules but are decisions about scope, and belong to
the campaign plan rather than here:

- **How many replicates, and one force field or two**, for 2027-01-15. This
  needs the tier B/C cost, which is **not yet measured** — see the note below.
- **Whether `--minimise-end-states` becomes the protocol**, and whether the 12
  finished runs are re-run. Registered in `notes/04_evidence_and_verdicts.md` §5d; waiting on array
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

---

## 10 — Every decision waiting on the user, in one place

Written 2026-12-23 evening. Each entry says what the decision is, what has
already been measured for it, what it costs to get wrong, and — the column that
matters most tonight — **whether anything is blocked until it is made**.

Nothing in this file is adopted. Where a draft exists it is named.

---

### Blocking — these stop work from starting

| # | decision | blocks | measured so far |
|---|---|---|---|
| **W1** | **Build a flagged, default-off water-placement option in `09a` and test it on one edge both ways?** | the C1 measurement, which cannot start without it | `notes/01_system_and_setup.md` §4 (our C1 trace) and §6 (`gmx solvate` at 29 ± 16%; SOLVATE/WarPP/WaterDock 60–75%; Behera et al. recommend SOLVATE by name) |

This is the same pattern as `--minimise-end-states`: implement it off by default,
measure it, and only then decide. Implementing is not adopting. But it is a
structural change to setup, so it is asked rather than assumed.

---

### Consequential — decide before the production campaign launches

| # | decision | why it cannot wait forever | state |
|---|---|---|---|
| **A1** | **Raise `equil_ns` above 6 ns?** | a cycle-closed network: Principle 1's corollary makes any change a rerun of everything done | 6 of 38 complex legs drift ≥3σ against 1 of 36 water legs; reproduces across seeds **and sites** (`A_020__A_050` 4.16σ then 5.10σ, same sign, 1 kJ/mol apart); follows the individual run, not the edge or the force field. **A longer discard is NOT the remedy** — 37 legs, zero dG shifts ≥2σ at `drop20`. **Test 4 resolved against it** (`notes/04_evidence_and_verdicts.md` §5p): `A_014__A_046` r11, a matched re-run of the worst-drifting leg in the set, came back **clean** — complex fwd 0.57σ and rev 0.4σ against r1's 3.3σ and 5.2σ, the reverse drift changing **sign** (+18.1 → −1.49 kJ/mol) — while the drift turned up on that run's *water* leg instead (2.64σ, where r1's was 0.37σ). So the 6-of-38 figure is a **per-run hazard rate, not a list of edges to fix**: re-running the flagged edges is not the remedy, and no edge is safe for having once looked clean. What would answer A1 is whether the hazard rate falls with `equil_ns`, which needs many runs per length — §5i showed `A_020__A_050` cannot carry it and the 15 ns arm is closed. **A1's scope shrinks in what must be re-run and grows in what must be measured** |
| ~~**A2**~~ | ~~**Adopt `--minimise-end-states`?**~~ **DECIDED 2026-12-24: adopted, now the default.** | same — structural, every edge | **RESOLVED on the evidence, open as a decision** (`notes/04_evidence_and_verdicts.md` §5j). Prediction 1 holds: `A_029__A_033` r7 completed at **+2.481 ± 0.812**, an edge that dies in 10–16 s without the flag. Prediction 2 holds: flag-off n=5 **−0.680** vs flag-on n=2 **−0.592** = **0.76σ**, inside the registered |Δ|<0.35, 2σ blocking condition not triggered. Scope: **wider than it looked** (`notes/04_evidence_and_verdicts.md` §5o). A second, unrelated edge `A_036__A_043` (B_extended) failed 2026-12-24 for the same reason — eq1 run from a state-A minimum, LINCS explosion at step 4 on the **water** leg, 3.4 h of GPU lost. Different tier, different leg, different mechanism, and the two failures sit at **opposite ends of the dummy-atom range** (1 and 11 of 0–11), so nothing screens for it. This is a failure mode of the protocol, not a property of A_033. Still bound to C4 and Principle 1's corollary. **Decision:** the user's call, made twice and on the evidence above. The argument that settled it: the state-A minimisation runs `free-energy = no`, so atoms that are dummies in A contribute nothing to the energy or the force wherever they sit — **state A's Fmax cannot see a state-B clash and no amount of further state-A minimisation can remove one** (the fatal edge and a healthy one come out at Fmax 472.36 and 472.58). There is therefore no screen, so it cannot be applied selectively; it is on everywhere or nowhere. `09a` default flipped, opt out with `--no-minimise-end-states`. |
| **A3** | **Rerun the 18 finished runs?** | follows from A1 and A2 | — |
| **A4** | **Should gate Q4 read 09j's aggregates instead of r1 of each edge?** | it changes a gate verdict, so it is not mine to change | Q4 currently reads single replicates: gaff2 `−0.698 / +2.691 / −1.219 = +0.774 ± 0.525 (1.5σ)`. On aggregates, now that `A_002__A_020` has 5 planned replicates and `A_020__A_050` has 2, the same triangle reads **+0.389 ± 0.673 (0.58σ)** — a better number from more data. See `notes/04_evidence_and_verdicts.md` §5l |
| ~~**B3**~~ | ~~**Tier switch length: keep 50 ps on tier A?**~~ | **DECIDED 2026-12-24: keep 50 ps** | `production_plan.csv` needs no edit (A_standard already 50 ps on 57 edges). Evidence in `notes/04_evidence_and_verdicts.md` §6a: the only controlled test cost **2.42x** for a ddG matching to 0.008 kcal/mol — though it was run on `A_002__A_020`, the **lowest-dissipation edge on disk**, so it measured where there was least to gain |
| ~~**B4**~~ | ~~**Set switch length from measured hysteresis rather than tier?**~~ | **DECIDED 2026-12-24: no** | `notes/04_evidence_and_verdicts.md` §6a. The rule would escalate the edges that look like the C_heavy bridges — and those already run 200 ps while holding the two **worst** rows in the table (87.05 and 80.05 kJ/mol, zero crossings), so a longer switch does not solve them either. **B4's premise still stands and moves to A1:** `A_019__A_046` sits in `A_standard` at 50 ps with **55.0 kJ/mol and zero crossings**. High hysteresis should buy **equilibration and replicates**, which is what 09m said of both r12 and r13 |
| ~~**B1**~~ | ~~**C1 buried water: which of four options?**~~ | **DECIDED 2026-12-24: leave it out, and say so** | `notes/04_evidence_and_verdicts.md` §6b. Placing it changed ddG by **1.922 ± 1.288 = 1.49σ** (not resolvable), **doubled the replicate scatter** (SD 2.13x), and **did not control site occupancy** — r11 split anyway while 2 of 3 no-water runs had bulk water enter in eq0 and leave by eq1. Not because placement is proven wrong, but because nothing recommends it. The design error is named: the test ran on `A_018__A_035`, which holds the two worst-overlap legs on disk, so an effect this size was under the noise floor by construction. Any re-test goes on a low-dissipation edge, 3 replicates per arm, `--keep-raw` |
| **B2** | **Jan 15 scope — how many force fields × replicates?** | the deadline | **first real numbers in** (`notes/04_evidence_and_verdicts.md` §5o). The plan's tier *ratio* is good (est. B/A 1.85 vs planned 1.83) but its absolute hours are optimistic by about a third: A_standard measured **2.314 h** over 7 honest runs against 1.75 h planned (+32%), B_extended complex leg alone **2.90 h** with the total est. 4.27 h against 3.2 h (+33%). The overrun tracks the **host, not the plan**: A_standard is 1.492 h on ada and 2.145 h on the desktop (both 4090) against 2.351 ± 0.176 h on syntax (A40, n=5), and the first complete C_heavy came in at **6.726 h on the desktop against 6.5 h planned — 3.5% over, not 32%**. So the question is **which machines January's runs sit on**: A40 work needs ×1.3 on every plan hour, 4090 work roughly ×1.0. Still confounded — one run per 4090 host, on different edges, and the C_heavy point is a charge bridge; `A_001__A_007` will give the first non-bridge C_heavy and the first on an A40 together **Measured again (`notes/04_evidence_and_verdicts.md` §5z): the A40 penalty is tier-dependent, not a constant.** On syntax's A40, holding the host fixed, A_standard runs **1.34x** plan (2.351 ± 0.176 h vs 1.75, n=5) and C_heavy runs **1.52x** (9.883 h vs 6.5, n=1) — so the ×1.3 figure is an A_standard number and must not be carried to the heavy tiers. Budget C_heavy on an A40 at **1.5x plan** |

| ~~**B5**~~ | ~~**Preserve the MPS server log in 09h?**~~ | **DECIDED 2026-12-24: yes** | Done in `c7faaf3`. `cleanup()` now copies `CUDA_MPS_LOG_DIRECTORY` to `$ROOT/logs/mps/<jobid>_<taskid>/` before the `rm -rf "$MPS_ROOT"`; no simulation parameter changed, and the `rm` stays so `/tmp` does not fill. Copy logic tested standalone including the non-array fallback, pushed to gpfs, and verified live on syntax at the same commit. **Tier B attempt 4 is submitted as `505832`, held** (`JobHeldUser`, priority 0, consuming nothing) because the warden reports the user's own `prefold-uniform` arrays waiting for a GPU — it releases when a slot is genuinely free. If it fails again, the server-side log will be at `logs/mps/505832_1/` |

**A1 and A2 should be decided together.** Both are structural, both force a
rerun, and deciding them separately means rerunning twice.

---

### Deferrable — settle any time before the submission is assembled

`C1` microstate weighting for `A_053_R`/`A_053_S`; `C2` `--network-ddg`
(draft: `measured`); `C3` `A_052` pKa (draft: option 3 with a pre-registered
fallback); `C4` the exclusion rule; `C5` how mixed-tier triangles are reported.
Drafts for all of these are in `notes/05_decisions_and_automation.md`; none costs GPU time.

---

### Housekeeping — a yes or no, no analysis needed

`D1` release ada's 430 held tasks (`384512`, `384513`); `D2` invert
`configs/work_split.json`; `D3` clean `/gpfs/jaeohshin/work/{bench,gmx_build}`;
`D4` how many of syntax's 8-GPU QOS allowance this project may hold while the
user's own jobs run (currently self-capped at 6, leaving 2).

---

### Already closed, so they are not on this list

The syntax/ada build equivalence (`notes/03_protocol_and_principles.md`: 11 energy terms bitwise identical;
desktop 0.44 replicate SD from the syntax mean); the A10's real capacity
(0.81× a 4090 per edge, not 0.56×); the reported-error-to-replicate-spread ratio
(1.22); the pocket half of rule 0 (`notes/01_system_and_setup.md` §§1–4); whether a longer discard
cures the drift (`notes/03_protocol_and_principles.md`, it does not).

---

## 11 — Automation policy

**Status: POLICY IN FORCE, approved by the user 2026-12-24.** Drafted the same
day; the overlap rule (P2) was revised before approval after it was checked
against its own citation and against our finished runs, and the rule for when
an edge enters the ladder (P3) was approved as rewritten. From here on a change
to any number below is a change to the policy and needs the user (P8).

**Not yet executed by code.** `scripts/09n_week_driver.py` does not read these
thresholds; until it does, they bind whoever judges a result by hand, and the
only part that runs on its own is `09m`'s low-overlap warning.

What this file is. Every decision the pipeline makes between the start of a
campaign and the assembly of a submission, written down **before the data that
will be judged by it exists**. Each decision gives a measurement, a threshold,
an action, and the aggregate condition under which the pipeline stops and asks
a human instead.

Why it has to be written first. A threshold chosen after seeing the results is
fitted to those results. In a blind challenge that is the exact failure mode:
the submission would be tuned to look good by a criterion the data itself
suggested. Every number here is therefore a commitment, and changing one is a
commit with a reason, dated, before the data it affects.

---

### P0 — The four governing rules

**Core idea.** The pipeline applies rules; it does not choose them. It logs
everything it does. It stops on aggregates, not on individuals.

**Detail.**

1. **Pre-registration.** A threshold may only be changed by editing this file
   and committing it, with the reason, before the runs it governs start. A
   threshold changed after the fact invalidates every edge already judged by
   the old one, and the affected edges are re-judged under whichever version is
   named in the method report.
2. **No language models inside the loop.** Every per-edge and per-run decision
   is arithmetic on a committed number. An LLM in that position is not
   reproducible, not auditable, not unit-testable, and drifts across the 108
   edges it would be asked about. Agents are used *outside* the loop: literature
   sweeps, first-response diagnosis when a tripwire fires, and drafting the
   method report. See P8.
3. **Every automated decision is logged and reversible.** `outputs/week_decisions.json`
   already carries the format: what, why, result, timestamp. A decision that
   discards or overwrites data is not reversible and therefore is not automated
   (P8).
4. **Tripwires are on aggregates.** Five edges failing a gate is five edge
   problems and the ladder handles them. Fifty edges failing the same gate is
   one protocol problem, and no ladder can fix it — only a human can. Every
   policy below carries an aggregate stop.

---

### P1 — A run that fails to produce output

**Core idea.** Retry on different hardware twice, then stop trying and say so.
Infrastructure failure must never be silently converted into a scientific
result or into a silently missing edge.

**Detail.**

- **Measure.** A run is failed if, after its job leaves the queue, either
  `edge_summary.json` is absent, or the campaign log contains `FAILED`,
  `Traceback`, or a GROMACS fatal error.
- **Threshold.** Up to **2 retries**, each required to land on a different
  node where the scheduler allows it.
- **Action.** Retry → if a node accumulates **3 distinct failed runs within
  24 h**, exclude it and record the exclusion → after 2 retries, mark the edge
  `infrastructure-failed` and leave it for a human. Do not advance it up the
  quality ladder: a crashed run is not evidence about the edge.
- **Aggregate stop.** More than **10 %** of runs started in a rolling 24 h
  window fail → halt the campaign and page.
- **Grounding.** A SLURM task reporting `COMPLETED 0:0` does not mean the run
  succeeded; this project has seen tasks exit clean with no summary written
  (`notes/04_evidence_and_verdicts.md` §5t). Two tier-B failures this week were identical 00:01:11 CUDA
  faults on one node that fourteen isolated reruns could not reproduce
  (`notes/04_evidence_and_verdicts.md` §5q–5v), which is exactly the shape of failure a retry policy
  handles and a diagnosis policy cannot.

---

### P2 — The edge overlap warning

**Core idea.** Measure the **overlap of an edge's forward and reverse work
distributions**, because that is the quantity published work ties directly to
outcome — and attach a **warning** when it is very low. Never reject an edge on
overlap alone. Not dissipation, and not the crossing count this project
invented.

*Revised 2026-12-24, the same day it was drafted. The first draft made this a
pass/fail gate with a fail line at 0.10. Three things were wrong with it, all
found by reading the paper it cited and by applying it to our own finished
runs; see Grounding.*

**Detail.**

- **Measure.** The overlap coefficient — the area where the two work densities
  intersect — per leg, as `scripts/09m_work_diagnostics.py` computes it, in
  **three estimates of the same area**:

  ```
  hist    60 shared bins over the union of the samples   (biased low)
  kde     Gaussian KDE, Scott bandwidth                  (no bin edges; smooths)
  gauss   two fitted normals, overlapped analytically    (assumes Gaussianity)
  ```

  An edge takes the **minimum over its complex and water leg** of each. All
  three are reported. Reported alongside, and likewise not acted on: dissipated
  work `W_diss = hysteresis / 2`, and the crossing count.

- **Thresholds.**

  | overlap | label | action |
  |---|---|---|
  | ≥ 0.50 | — | none |
  | 0.01 – 0.50 | — | none; the three numbers are reported |
  | **all three estimates < 0.01** | `low_overlap` **warning** | **kept**, carried into the submission with the label; see P3 for what the label does |

  The warning requires all three to agree, so that no edge is labelled for the
  histogram's bin-edge artefact alone.

- **Aggregate stop.** More than **30 %** of completed edges carry `low_overlap`
  → halt and page. At that rate the protocol is wrong, not the edges.

- **Grounding.**
  *The definition is published and is ours exactly.* Wan, Bhati & Coveney, JCTC
  19, 7846 (2023), full text read 2026-12-24: "we define an overlap coefficient
  as the area of intersection of the two probability density functions", of
  "the forward and reverse work values from the complex simulations". It is the
  work-distribution overlap, not the λ-window overlap matrix of MBAR. It is
  dimensionless, and measured to be unit-independent: recomputing our legs in
  kcal/mol instead of kJ/mol moves it by at most 0.001.
  *Their outcome classes.* Over 503 ligand pairs at 250 ps: **zero overlap, 19
  of 30 pairs (63.3 %)** worse than 2 kcal/mol against experiment; **between 0
  and 0.5, 53 of 279 (19.0 %)**; **above 0.5, 5 of 194 (2.6 %)**.
  *Their conclusion, which the first draft contradicted.* "The absence of
  overlap does not lead to an abrupt increase in the inaccuracy of predicted
  binding free energy differences. Therefore, we would recommend that **a
  warning message be issued instead of rejecting the free energy estimate**
  when the overlap is low or absent." Hence a label and not a verdict.
  *The 0.01 line is the one published floor.* "The BAR implementation of CHARMM
  employs a ≥1 % overlap as a guideline for generating free energy predictions"
  (their ref 47). The first draft's 0.10 had no source and was ten times
  stricter. Klimovich, Shirts & Mobley, JCAMD 29, 397 (2015) give **0.03** as "a
  caution sign", but for the overlap *matrix* between λ windows — a related
  quantity, not this one, and so not used as the line.
  *Why three estimates.* Wan et al. state no estimator: their full text contains
  no "histogram", "bins", "kernel" or "density estimate". And the estimator
  matters most exactly where the line is drawn
  (`notes/04_evidence_and_verdicts.md` §6e): a histogram overlap is biased
  downwards, more so with more bins, and at 60 bins and n = 80 it reports
  0.000 for legs whose smooth estimates are 0.01–0.07. Of the 12 legs on disk
  at exactly 0.000 by histogram, **6 are above 0.01 by KDE**.
  *What our own runs say.* Of 40 finished runs, by the largest of the three
  estimates on the complex leg: **0 reach 0.50, 35 lie between 0.01 and 0.50, 5
  are below 0.01.** Under the first draft every one of the 40 would have been
  sent up the ladder. And overlap does not track reliability here:
  `A_002__A_020` sits at 0.09–0.31 by histogram, yet it is the most reproducible
  edge we have, replicate SD 0.180 kcal/mol over 10 gaff2 runs at 50 ps, while
  `A_020__A_050` in the same band has SD 1.888 over 6.
  *Why our overlaps sit below theirs.* Their recommended protocol is 250 ps
  transitions from 5 × 10 ns of end-state sampling; ours is 50 ps from 6 ns.
  A fivefold shorter switch dissipates more. Their percentages therefore do
  not transfer to us as numbers, only as a direction.
  Wu & Kofke, JCP 123, 054103 (2005) show the relative entropy between the two
  work distributions equals `βW_diss` exactly, which is why dissipation is
  reported: it is the same information on a log scale, and it is what
  Jarzynski, PRE 73, 046105 (2006) showed the required number of transitions
  grows exponentially in. Dissipation is *not* the measure because Beyer et al.
  (arXiv 2026) demonstrate intermediates that cut estimator MSE by >10× while
  "need not dissipate less work". The crossing count is not the measure because
  no published work counts crossings or sets a threshold on them — this project
  invented it (`notes/04_evidence_and_verdicts.md` §6d).

---

### P3 — The escalation ladder

**Core idea.** A failed edge climbs a fixed ladder, cheapest rung first. It
never waits for a human until the ladder is exhausted.

**Detail.**

- **What puts an edge on the ladder** (rewritten 2026-12-24, when P2 stopped
  being a gate; approved by the user the same day). **An outcome failure, never overlap alone.** An edge enters
  when it is the suspect of a failing cycle (P5), or when it is still moving at
  the replicate cap (P4) *and* carries P2's `low_overlap` label. The label
  decides the rung:

  | the edge is | enters at |
  |---|---|
  | P5 suspect, with `low_overlap` | rung 1 |
  | P5 suspect, without it | rung 2 (as P5 states) |
  | P4 `unconverged`, with `low_overlap` | rung 1 |
  | P4 `unconverged`, without it | not on the ladder — flagged and carried (as P4 states) |
  | `low_overlap` and nothing else | not on the ladder — labelled and carried |

  Where the sampling evidence and the outcome evidence agree, the edge is
  removed, which is free. Where only one speaks, the cheaper reading is kept.

| rung | action | cost | when it is skipped |
|---|---|---|---|
| 1 | **Reroute**: drop the edge, use an existing path between the same two ligands | **zero** | charge bridges (no alternative path exists) |
| 2 | **More replicates**, up to the P4 cap | ~1 run each | the edge is already at the cap |
| 3 | **Split the path**: charge bridges → 3-step (decharge / vdW / recharge). Others → insert an intermediate ligand | ~2× the edge | — |
| 4 | **Drop and flag** in the submission | zero | — |

- **Rung 1 is always available for ordinary edges and never for charge
  bridges.** Measured on our own network, 2026-12-24: all **108 edges have an
  alternative path**; no edge is a graph bridge; minimum ligand degree is 2; the
  network tolerates 10 random edge losses with a 6 % chance of fragmenting and
  44 cycles left. But removing the **4 charge bridges** (`A_027_q1__A_027`,
  `A_052__A_052_q2`, `A_033__A_048`, `A_018__A_035`) splits the network in two
  and strands the 6 ligands of the second charge class. Those four go straight
  to rung 3.
- **Rung 3 may only be entered by a human-approved design**, because it changes
  the chemistry of the network, not a parameter. The pipeline prepares the
  proposal (which edge, which split, the cost) and stops.
- **Aggregate stop.** More than **10 edges** reach rung 3 → halt and page: that
  many is a network design problem.
- **Grounding.** Wu & Kofke, JCP 123, 084109 (2005): "Stages should always be
  constructed such that work is performed only into a system that has a
  phase-space subset relation with the starting system. Thus **multiple stages
  are required** if the systems of interest are not such that one forms a
  phase-space subset with the other." Goette & Grubmüller, JCC 30, 447 (2009)
  used exactly a 3-step chain (charges off / vdW / charges on) for their larger
  perturbations and halved the cost at equal accuracy. Pohorille, Jarzynski &
  Chipot, JPCB 114, 10235 (2010) list "stratifying the reaction pathway" among
  the measures that "offer significant gains". For intermediate *ligands*,
  Furui et al., JCIM (2025) (PairMap) report MAE **0.93 vs 1.70 kcal/mol**
  against conventional intermediate insertion on nine hard compounds.
  Lengthening the switch is **not** a rung: Wan 2023 lengthened BACE_scaff 8×
  (250 ps → 2 ns) and "the overlap between the two distributions does not
  manifest a significant increase"; Aldeghi, Gapsys & de Groot, ACS Cent Sci 4,
  1708 (2018) and Goette & Grubmüller both place the accuracy plateau at ~80 ps,
  and this project measured its own null at 2.42× cost (`notes/04_evidence_and_verdicts.md` §5y).

---

### P4 — In what order the work is done, and how many replicates an edge gets

**Core idea.** Run the **whole network once** before repeating anything. Then
spend replicates where the first pass says they are needed, most doubtful edge
first, for as long as the budget lasts. An edge stops getting replicates when
one more stops moving its answer, and never gets more than 5.

*Revised 2026-12-24 at the user's decision, the day it came into force. The
first version gave every edge a floor of 3 replicates. The objection: the
challenge scores a ranking of 50 compounds, and a campaign that repeats some
edges five times while others have never run has no ranking at all.*

**Detail.**

- **Order of work.** Every site works on the same step and takes its runs
  from one shared list (below), so that no run is made twice.
  1. The whole network once in **gaff2** (108 runs). From here on there is a
     complete ranking and every cycle closes in one force field.
  2. The whole network once in **openff230** (108 runs).
  3. Further replicates, one edge at a time, in this order of priority:
     edges named by a cycle that does not close (P5); edges carrying the
     low-overlap warning (P2); then by how far the two force fields disagree;
     then by the size of the run's own error. No thresholds on the last two —
     they are a ranking, and the budget decides how far down it goes.
  4. With what budget is left, a second replicate for every remaining edge.

  **After steps 1 and 2 the work stops** (user decision, 2026-12-24): the
  user looks at the complete first pass before any edge is repeated. Nothing
  submits step 3 by itself; `configs/dispatch.json` lists replicate 1 only.
- **How the three sites share the list** (user decision, 2026-12-24).
  - *One record of who has taken which run*, in `outputs/claims/` on /gpfs
    (`09v_claims.py`). ada and syntax mount /gpfs; the desktop asks over ssh.
    Taking a run is a `mkdir`, so two sites asking at once cannot both get
    it — measured: 300 runs asked for by both clusters at the same instant,
    300 taken once, none twice. A site that cannot reach the record does not
    start a run.
  - *A cluster job is not given a run when it is submitted.* It takes the
    first free one when it starts (`09h_ada_edge.sbatch next`), so a job
    waiting days in ada's queue holds nothing while it waits. The desktop
    takes the heaviest edges first and the clusters the lightest, so they
    work towards each other; the desktop's 4090 loses least on the long edges
    (an A40 is 1.52× slower on the heaviest tier, 1.34× on the lightest).
  - *Jobs are submitted by `09w_dispatch.py`*, run on the desktop by cron
    every 15 minutes. Limits, from `configs/dispatch.json`: on **ada at most
    2** of this project's jobs, running and waiting together; on **syntax 8
    minus every job the user has there**, of any project — the user's limit
    is 8 GPUs and this project takes what their own work leaves free. (This
    replaces the earlier rule of at most 6 for this project.) *Updated
    2026-12-25: desktop and ada switched off (`enabled: false`); syntax capped
    at **6** FEP jobs (`max_jobs: 6`, `max_all_my_jobs: 8`), letting already
    running jobs finish without cancellation.*
  - *A run whose holder is gone is given back* only when the SLURM job is
    no longer in the queue **and** sacct says it ended, or the desktop
    process has died. Until then it waits: a run that waits costs time, a
    run given back too early costs a duplicate.
  - *It stops by itself* on a site whose last 3 attempted runs all failed,
    and says so in the status. It never cancels a job or stops a worker.
  - *Twice a day*, at 05:00 and 17:00 (`push_hours` in
    `configs/dispatch.json`), the status files are committed and pushed to
    GitHub and /gpfs, so the state can be read from anywhere.
- **What one pass can and cannot tell.** It can show a cycle that does not
  close, a low overlap, a disagreement between force fields, a large error
  bar. It cannot show replicate-to-replicate movement, which needs two runs.
  An edge that looks unremarkable after one run has not been shown to be
  converged.
- **Measure.** `|ΔΔG(n) − ΔΔG(n−1)|` in kcal/mol, where `ΔΔG(n)` is the mean
  over the first n replicates.
- **Thresholds.** An edge is **settled** at **n ≥ 3** with a change **< 0.20
  kcal/mol**. Cap **n = 5**. An edge still moving by **> 0.20** at n = 5 is
  flagged `unconverged`. An edge with 1 or 2 replicates is **not judged**: it
  is carried into a submission with its replicate count beside it, neither
  trusted nor dropped.
- **Aggregate stop.** More than **20 %** of edges reach the cap still moving →
  halt and page.
- **Grounding.** Wan 2023 measured the movement directly: replica 1 → 2 moves
  ΔG by **0.38 kcal/mol** on average (0.07 for JNK1, **1.31** for BACE_scaff),
  and 5 → 6 by **0.19**, with 10 of 14 systems below that and all but one below
  0.42. Our 0.20 is their 5→6 figure. Those same numbers are why an edge with
  one run is labelled *not judged* and not treated as an answer: "A single
  replica is shown to be unreliable." The cost is why the floor of 3 for every
  edge was given up: three passes are about 2100 GPU-h against roughly 700
  for one, and only the one is certain to fit before 2027-01-15. Their worst system, BACE_scaff, needed
  **12 replicas** to fall under 0.42 — which is why an edge at the cap is
  flagged rather than treated as converged. Vassaux et al., JCTC (2021) find
  predictions **5× more uncertain** without ensemble averaging; Pushkaran et
  al., IJBM (2025), independently, that "reproducibility and accuracy depend
  more on the number of replicas than on the simulation length"; Aldeghi 2018
  reach the same conclusion by the √N scaling of repeats. This project's own
  data agrees: on `A_020__A_050` the gaff2 replicate spread is **±1.72
  kcal/mol** over 6 replicates, larger than the **0.91** mean absolute
  difference between the two force fields.

---

### P5 — Cycle closure

**Core idea.** Judge a triangle against its own propagated error, not against
an absolute tolerance, and let the triangles vote on which edge is at fault.

**Detail.**

- **Measure.** For each of the 54 independent cycles, the signed sum of ΔΔG
  around it, and `σ_cycle` propagated from the member edges' replicate standard
  errors.
- **Threshold.** A cycle fails at **|sum| > 2 σ_cycle**. The edge appearing in
  the largest number of failing cycles is the suspect and enters the P3 ladder
  at rung 2.
- **Aggregate stop.** More than **25 %** of cycles failing → halt and page: a
  closure failure that widespread is a protocol or force-field problem, not an
  edge.
- **Grounding.** Closure is this project's main internal quality signal and the
  one place it exceeds the reference protocol, which has no cycles
  (`scripts/09l` docstring). An absolute tolerance is the wrong kind of
  threshold — `09l`'s own comment says so — because a cycle of three
  well-converged cheap edges and a cycle containing a charge bridge do not
  deserve the same number.

---

### P6 — When the campaign stops and a submission is assembled

**Core idea.** The calendar decides, at a replicate boundary, with the
submission cooldown built in.

**Detail.**

- **Measure.** Wall-clock against the deadline, and campaign completeness.
- **Thresholds.** Freeze at **deadline − 72 h**: no new runs start; running
  runs finish. Assemble and validate at **deadline − 48 h**, which is the
  challenge's own submission cooldown, so a failed validation still leaves one
  attempt. Assemble from **every edge's runs under the current settings**,
  whatever their number, provided the network is complete — every edge has at
  least one. Replicate counts are uneven by design (P4): each edge is reported
  with its own count and its own error. *Until 2026-12-24 this required a
  complete replicate-major prefix, every edge at the same n; P4's order of
  work replaced that.*
- **Dates.** Intermediate leaderboard **deadline 2027-01-15** (released
  2027-01-25). Final **deadline 2027-03-25 23:59 UTC**. A live leaderboard
  scores a 24/50 subset continuously with a 48 h cooldown and should be used
  for feedback before 2027-01-15 (`notes/02_challenge_and_network.md`).
- **Aggregate stop.** If at freeze the network is **not complete in at least
  one force field**, page before submitting: there is no ranking to submit.
  A complete network where most edges have one run can be submitted, with the
  knowledge that a single run carries roughly 0.4 kcal/mol of noise that
  replicates would have removed.
- **Grounding.** `09g` already orders the campaign replicate-major, for this
  reason: "A complete network at n=1 closes all 54 cycles and can be submitted;
  a third of the network at n=3 cannot."

---

### P7 — The tripwires, in one place

| # | condition | meaning |
|---|---|---|
| P1 | > 10 % of runs fail in 24 h | infrastructure, not science |
| P2 | > 30 % of edges carry the `low_overlap` warning | the protocol is wrong |
| P3 | > 10 edges reach rung 3 | the network design is wrong |
| P4 | > 20 % of edges at the replicate cap still moving | sampling is insufficient network-wide |
| P5 | > 25 % of cycles fail closure | protocol or force field |
| P6 | complete prefix n < 3 at freeze | not enough was finished |

**When a tripwire fires**, the pipeline halts, and an agent is given the logs
and the relevant notes and asked for a diagnosis with its evidence and a
proposed policy change. It does not apply the change. A human reads the draft
and decides. This is the one place an agent sits in the decision path, and it
sits there as a reader, not as a decider.

---

### P8 — What is never automated

**Core idea.** Anything that cannot be checked against a number, and anything
that cannot be undone.

**Detail.** The pipeline must stop and ask for:

1. **Any change to a simulation parameter.** By Principle 1's corollary the
   parameters are frozen across the network; two edges of a cycle run under
   different settings break closure in a way no diagnostic can separate from a
   sampling problem (`scripts/09l` docstring).
2. **Any change to this document.** Including the 0.01 line at P2.
3. **Entering ladder rung 3.** It changes the chemistry, not a parameter.
4. **Releasing held cluster jobs**, or any action that consumes another
   person's share of a shared machine.
5. **Deleting or overwriting data**, including re-running a finished edge in
   place.
6. **Diagnosing a failure mode not already in P1.** This week's CUDA fault is
   the worked example: the pipeline could have quarantined the node and
   retried, which is correct and sufficient; it could not have found that our
   own cleanup trap was deleting the MPS server log that would have explained it
   (`notes/03_protocol_and_principles.md`, "The log that would have answered it was deleted by our own
   cleanup").

---

### Open: the numbers that need the user's approval

| policy | number | confidence |
|---|---|---|
| P2 | overlap < 0.01 → warning | **published** (CHARMM's BAR guideline, via Wan 2023 ref 47) |
| P2 | a warning, not a rejection | **published** (Wan 2023) |
| P2 | all three estimates must agree | ours — Wan state no estimator |
| P2 | > 30 % edges warned → stop | ours |
| P3 | ladder entry needs an outcome failure (P4 or P5) | ours |
| P4 | 0.20 kcal/mol stopping rule | **published** (Wan 2023, 5→6) |
| P4 | whole network once, then replicates by need | ours (user decision 2026-12-24) |
| P4 | settled needs n ≥ 3; cap 5 | ours, consistent with the literature's "ensembles required" |
| P5 | 2 σ cycle tolerance | ours |
| P1 | 2 retries, 3 failures per node, 10 % in 24 h | ours, operational |
| P6 | freeze at −72 h, assemble at −48 h | −48 h is the challenge's cooldown |

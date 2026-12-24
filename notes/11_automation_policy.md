# 11 — Automation policy

**Status: DRAFT, 2026-12-24. Not in force until the thresholds below are
approved and this file is committed with `POLICY IN FORCE` at the top.**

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

## P0 — The four governing rules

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

## P1 — A run that fails to produce output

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
  (`notes/07` §5t). Two tier-B failures this week were identical 00:01:11 CUDA
  faults on one node that fourteen isolated reruns could not reproduce
  (`notes/07` §5q–5v), which is exactly the shape of failure a retry policy
  handles and a diagnosis policy cannot.

---

## P2 — The edge quality gate

**Core idea.** Judge an edge on the **overlap of its forward and reverse work
distributions**, because that is the quantity published work ties directly to
outcome. Not on dissipation, and not on the crossing count this project
invented.

**Detail.**

- **Measure.** The overlap coefficient of the two work distributions,
  computed non-parametrically so it is deterministic and auditable:

  ```
  bins   = ceil(sqrt(n_F + n_R)) shared bins spanning the union of the samples
  OVL    = sum_i min( f_F,i , f_R,i )        f = frequencies normalised to 1
  ```

  computed per leg; an edge takes the **minimum** of its complex and water leg.
  Reported alongside it, but not used as a gate: dissipated work
  `W_diss = hysteresis / 2`, and the crossing count.

- **Thresholds.**

  | OVL | verdict | action |
  |---|---|---|
  | ≥ 0.50 | pass | no further work |
  | 0.10 – 0.50 | marginal | ladder rung 2 (replicates) |
  | < 0.10 | fail | ladder rung 1 |
  | = 0 | fail, hard | skip to rung 3; rungs 1–2 do not help here |

- **Aggregate stop.** More than **30 %** of completed edges fail → halt and
  page. At that rate the protocol is wrong, not the edges.

- **Grounding.** Wan, Bhati & Coveney, JCTC 19, 7846 (2023) measured the
  relationship directly over 500+ transformations: with **zero overlap, 63.3 %**
  of pairs were worse than 2 kcal/mol against experiment; with **overlap > 0.5,
  only 2.6 %** were. The 0.5 boundary is theirs. The 0.1 boundary is ours, set
  as the midpoint of the interval they did not resolve, and it is the weakest
  number in this document — it should be revisited once replicate 1 of the
  network has produced an OVL distribution over all 108 edges.
  Klimovich, Shirts & Mobley, JCAMD 29, 397 (2015) give the nearest published
  low-overlap caution for a related quantity: below **0.03** on the overlap
  matrix "not only will the estimated variance increase but the free energy
  estimate itself will likely be substantially incorrect, perhaps by far more
  than the estimated variance."
  Wu & Kofke, JCP 123, 054103 (2005) show the relative entropy between the two
  work distributions equals `βW_diss` exactly, which is why dissipation is
  reported: it is the same information on a log scale, and it is what
  Jarzynski, PRE 73, 046105 (2006) showed the required number of transitions
  grows exponentially in. Dissipation is *not* the gate because Beyer et al.
  (arXiv 2026) demonstrate intermediates that cut estimator MSE by >10× while
  "need not dissipate less work": minimising dissipation does not guarantee
  convergence. The crossing count is not the gate because no published work
  counts crossings or sets a threshold on them — this project invented it
  (`notes/07` §6d).

---

## P3 — The escalation ladder

**Core idea.** A failed edge climbs a fixed ladder, cheapest rung first. It
never waits for a human until the ladder is exhausted.

**Detail.**

| rung | action | cost | when it is skipped |
|---|---|---|---|
| 1 | **Reroute**: drop the edge, use an existing path between the same two ligands | **zero** | charge bridges (no alternative path exists) |
| 2 | **More replicates**, up to the P4 cap | ~1 run each | OVL = 0 |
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
  and this project measured its own null at 2.42× cost (`notes/07` §5y).

---

## P4 — How many replicates an edge gets

**Core idea.** Stop adding replicates when one more stops moving the answer,
with a floor of 3 and a cap of 5. Edges that are still moving at the cap are
flagged, not silently accepted.

**Detail.**

- **Measure.** `|ΔΔG(n) − ΔΔG(n−1)|` in kcal/mol, where `ΔΔG(n)` is the mean
  over the first n replicates.
- **Thresholds.** Floor **n = 3**. Stop when the change is **< 0.20 kcal/mol**.
  Cap **n = 5**. An edge still moving by **> 0.20** at n = 5 is flagged
  `unconverged` and carried into the submission with that flag, not dropped.
- **Aggregate stop.** More than **20 %** of edges reach the cap still moving →
  halt and page.
- **Grounding.** Wan 2023 measured the movement directly: replica 1 → 2 moves
  ΔG by **0.38 kcal/mol** on average (0.07 for JNK1, **1.31** for BACE_scaff),
  and 5 → 6 by **0.19**, with 10 of 14 systems below that and all but one below
  0.42. Our 0.20 is their 5→6 figure. Their worst system, BACE_scaff, needed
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

## P5 — Cycle closure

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

## P6 — When the campaign stops and a submission is assembled

**Core idea.** The calendar decides, at a replicate boundary, with the
submission cooldown built in.

**Detail.**

- **Measure.** Wall-clock against the deadline, and campaign completeness.
- **Thresholds.** Freeze at **deadline − 72 h**: no new runs start; running
  runs finish. Assemble and validate at **deadline − 48 h**, which is the
  challenge's own submission cooldown, so a failed validation still leaves one
  attempt. Assemble from the largest **complete replicate-major prefix** —
  every edge at n, never a network where some edges have 5 replicates and
  others 1.
- **Dates.** Intermediate leaderboard **deadline 2027-01-15** (released
  2027-01-25). Final **deadline 2027-03-25 23:59 UTC**. A live leaderboard
  scores a 24/50 subset continuously with a 48 h cooldown and should be used
  for feedback before 2027-01-15 (`notes/03`).
- **Aggregate stop.** If the complete prefix at freeze is **n < 3**, page
  before submitting: the literature above says a 1- or 2-replicate submission
  carries roughly 0.4 kcal/mol of avoidable noise and will not tell us what we
  want to learn from the leaderboard.
- **Grounding.** `09g` already orders the campaign replicate-major, for this
  reason: "A complete network at n=1 closes all 54 cycles and can be submitted;
  a third of the network at n=3 cannot."

---

## P7 — The tripwires, in one place

| # | condition | meaning |
|---|---|---|
| P1 | > 10 % of runs fail in 24 h | infrastructure, not science |
| P2 | > 30 % of edges fail the overlap gate | the protocol is wrong |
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

## P8 — What is never automated

**Core idea.** Anything that cannot be checked against a number, and anything
that cannot be undone.

**Detail.** The pipeline must stop and ask for:

1. **Any change to a simulation parameter.** By Principle 1's corollary the
   parameters are frozen across the network; two edges of a cycle run under
   different settings break closure in a way no diagnostic can separate from a
   sampling problem (`scripts/09l` docstring).
2. **Any change to this document.** Including the "weakest number" at P2.
3. **Entering ladder rung 3.** It changes the chemistry, not a parameter.
4. **Releasing held cluster jobs**, or any action that consumes another
   person's share of a shared machine.
5. **Deleting or overwriting data**, including re-running a finished edge in
   place.
6. **Diagnosing a failure mode not already in P1.** This week's CUDA fault is
   the worked example: the pipeline could have quarantined the node and
   retried, which is correct and sufficient; it could not have found that our
   own cleanup trap was deleting the MPS server log that would have explained it
   (`notes/06`, "The log that would have answered it was deleted by our own
   cleanup").

---

## Open: the numbers that need the user's approval

| policy | number | confidence |
|---|---|---|
| P2 | OVL ≥ 0.50 pass | **published** (Wan 2023) |
| P2 | OVL < 0.10 fail | **ours** — the weakest number here |
| P2 | > 30 % edges fail → stop | ours |
| P4 | 0.20 kcal/mol stopping rule | **published** (Wan 2023, 5→6) |
| P4 | floor 3, cap 5 | ours, consistent with the literature's "ensembles required" |
| P5 | 2 σ cycle tolerance | ours |
| P1 | 2 retries, 3 failures per node, 10 % in 24 h | ours, operational |
| P6 | freeze at −72 h, assemble at −48 h | −48 h is the challenge's cooldown |

# 10 — Every decision waiting on the user, in one place

Written 2026-12-23 evening. Each entry says what the decision is, what has
already been measured for it, what it costs to get wrong, and — the column that
matters most tonight — **whether anything is blocked until it is made**.

Nothing in this file is adopted. Where a draft exists it is named.

---

## Blocking — these stop work from starting

| # | decision | blocks | measured so far |
|---|---|---|---|
| **W1** | **Build a flagged, default-off water-placement option in `09a` and test it on one edge both ways?** | the C1 measurement, which cannot start without it | `notes/09` §4 (our C1 trace) and §6 (`gmx solvate` at 29 ± 16%; SOLVATE/WarPP/WaterDock 60–75%; Behera et al. recommend SOLVATE by name) |

This is the same pattern as `--minimise-end-states`: implement it off by default,
measure it, and only then decide. Implementing is not adopting. But it is a
structural change to setup, so it is asked rather than assumed.

---

## Consequential — decide before the production campaign launches

| # | decision | why it cannot wait forever | state |
|---|---|---|---|
| **A1** | **Raise `equil_ns` above 6 ns?** | a cycle-closed network: Principle 1's corollary makes any change a rerun of everything done | 6 of 38 complex legs drift ≥3σ against 1 of 36 water legs; reproduces across seeds **and sites** (`A_020__A_050` 4.16σ then 5.10σ, same sign, 1 kJ/mol apart); follows the individual run, not the edge or the force field. **A longer discard is NOT the remedy** — 37 legs, zero dG shifts ≥2σ at `drop20`. The 15 ns treatment arm (`a050long` r5/r6) is the measurement left |
| **A2** | **Adopt `--minimise-end-states`?** | same — structural, every edge | pre-flight PASS on CPU (Fmax<500 in 913 steps, T=296.3 K, 0 constraint errors vs 1). `A_029__A_033` r7, which dies in 10–16 s without the flag, reached 1.75 ns of eq1 with it. Harmlessness arms still running |
| **A3** | **Rerun the 18 finished runs?** | follows from A1 and A2 | — |
| **B3** | **Tier switch length: keep 50 ps on tier A?** | same | **three independent lines now agree**: gate Q1 (200 ps equal at matched cost, slightly more precise), our overlap diagnostic (0/80 transitions cross dG on every complex leg, hysteresis 38–55 kJ/mol), and Behera et al. 2025's own choice of 200 ps charge-conserving / 500 ps charge-changing. Ours: 50 ps on **57 of 108 edges**, 200 ps on the 4 bridges |
| **B1** | **C1 buried water: which of four options?** | setup change | see `notes/09` §5 and §6. "Leave it and say nothing" is now **measurably** wrong, not merely weakest |
| **B2** | **Jan 15 scope — how many force fields × replicates?** | the deadline | blocked on tier B/C cost, which has **zero** data points. Being measured tonight |

**A1 and A2 should be decided together.** Both are structural, both force a
rerun, and deciding them separately means rerunning twice.

---

## Deferrable — settle any time before the submission is assembled

`C1` microstate weighting for `A_053_R`/`A_053_S`; `C2` `--network-ddg`
(draft: `measured`); `C3` `A_052` pKa (draft: option 3 with a pre-registered
fallback); `C4` the exclusion rule; `C5` how mixed-tier triangles are reported.
Drafts for all of these are in `notes/08`; none costs GPU time.

---

## Housekeeping — a yes or no, no analysis needed

`D1` release ada's 430 held tasks (`384512`, `384513`); `D2` invert
`configs/work_split.json`; `D3` clean `/gpfs/jaeohshin/work/{bench,gmx_build}`;
`D4` how many of syntax's 8-GPU QOS allowance this project may hold while the
user's own jobs run (currently self-capped at 6, leaving 2).

---

## Already closed, so they are not on this list

The syntax/ada build equivalence (`notes/06`: 11 energy terms bitwise identical;
desktop 0.44 replicate SD from the syntax mean); the A10's real capacity
(0.81× a 4090 per edge, not 0.56×); the reported-error-to-replicate-spread ratio
(1.22); the pocket half of rule 0 (`notes/09` §§1–4); whether a longer discard
cures the drift (`notes/06`, it does not).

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
| **A1** | **Raise `equil_ns` above 6 ns?** | a cycle-closed network: Principle 1's corollary makes any change a rerun of everything done | 6 of 38 complex legs drift ≥3σ against 1 of 36 water legs; reproduces across seeds **and sites** (`A_020__A_050` 4.16σ then 5.10σ, same sign, 1 kJ/mol apart); follows the individual run, not the edge or the force field. **A longer discard is NOT the remedy** — 37 legs, zero dG shifts ≥2σ at `drop20`. **Test 4 resolved against it** (`notes/07` §5p): `A_014__A_046` r11, a matched re-run of the worst-drifting leg in the set, came back **clean** — complex fwd 0.57σ and rev 0.4σ against r1's 3.3σ and 5.2σ, the reverse drift changing **sign** (+18.1 → −1.49 kJ/mol) — while the drift turned up on that run's *water* leg instead (2.64σ, where r1's was 0.37σ). So the 6-of-38 figure is a **per-run hazard rate, not a list of edges to fix**: re-running the flagged edges is not the remedy, and no edge is safe for having once looked clean. What would answer A1 is whether the hazard rate falls with `equil_ns`, which needs many runs per length — §5i showed `A_020__A_050` cannot carry it and the 15 ns arm is closed. **A1's scope shrinks in what must be re-run and grows in what must be measured** |
| **A2** | **Adopt `--minimise-end-states`?** | same — structural, every edge | **RESOLVED on the evidence, open as a decision** (`notes/07` §5j). Prediction 1 holds: `A_029__A_033` r7 completed at **+2.481 ± 0.812**, an edge that dies in 10–16 s without the flag. Prediction 2 holds: flag-off n=5 **−0.680** vs flag-on n=2 **−0.592** = **0.76σ**, inside the registered |Δ|<0.35, 2σ blocking condition not triggered. Scope: **wider than it looked** (`notes/07` §5o). A second, unrelated edge `A_036__A_043` (B_extended) failed 2026-12-24 for the same reason — eq1 run from a state-A minimum, LINCS explosion at step 4 on the **water** leg, 3.4 h of GPU lost. Different tier, different leg, different mechanism, and the two failures sit at **opposite ends of the dummy-atom range** (1 and 11 of 0–11), so nothing screens for it. This is a failure mode of the protocol, not a property of A_033. Still bound to C4 and Principle 1's corollary |
| **A3** | **Rerun the 18 finished runs?** | follows from A1 and A2 | — |
| **A4** | **Should gate Q4 read 09j's aggregates instead of r1 of each edge?** | it changes a gate verdict, so it is not mine to change | Q4 currently reads single replicates: gaff2 `−0.698 / +2.691 / −1.219 = +0.774 ± 0.525 (1.5σ)`. On aggregates, now that `A_002__A_020` has 5 planned replicates and `A_020__A_050` has 2, the same triangle reads **+0.389 ± 0.673 (0.58σ)** — a better number from more data. See `notes/07` §5l |
| **B3** | **Tier switch length: keep 50 ps on tier A?** | same | **still unmeasured on tier A** (`notes/07` §5n). One of the three supporting lines has collapsed: the overlap diagnostic's 0/80 was measured on high-dissipation legs, and across all 28 complex legs on disk 14 cross zero times and 14 cross 1–11, set by dissipation and not tier. The apparent tier-A measurement of §5m was **not one** — `--switch-ps 200` never reached the mdp and both runs did 50 ps. Re-registered as r13/r14 with the per-leg flags. Gate Q1 stands but is the charge bridge, subsampled. Ours: 50 ps on **57 of 108 edges**, 200 ps on the 4 bridges **Now measured (`notes/07` §5y): 200 ps reproduces the 50 ps ddG to 0.008 kcal/mol and demonstrably nothing else.** Across the arm's two runs, complex hysteresis went 11.24 then 18.23 (spread 6.99, larger than the baseline's own SD of 2.79) and crossings 11 then 5, straddling the baseline's 7.4 ± 2.61 — the dissipation and overlap gains did not replicate. The one effect that did is a **2.42x wall-time cost**. Two runs tonight instead pointed at equilibration: 09m's reading on both r12 and r13 was *lengthen `equil_ns`, not the switches* |
| **B4** | **Set switch length from measured hysteresis rather than tier?** | it is the same rerun as B3, so decide with it | hysteresis varies **4× within `A_standard`** (13.2–55.0 kJ/mol) and crossings 0–11, so a per-tier switch length cannot track the per-edge quantity that decides whether a switch is too fast. See `notes/07` §5m **Now measured (`notes/07` §5y): 200 ps reproduces the 50 ps ddG to 0.008 kcal/mol and demonstrably nothing else.** Across the arm's two runs, complex hysteresis went 11.24 then 18.23 (spread 6.99, larger than the baseline's own SD of 2.79) and crossings 11 then 5, straddling the baseline's 7.4 ± 2.61 — the dissipation and overlap gains did not replicate. The one effect that did is a **2.42x wall-time cost**. Two runs tonight instead pointed at equilibration: 09m's reading on both r12 and r13 was *lengthen `equil_ns`, not the switches* |
| **B1** | **C1 buried water: which of four options?** | setup change | see `notes/09` §5 and §6. "Leave it and say nothing" is now **measurably** wrong, not merely weakest. The placement test is **not yet decidable**: `A_018__A_035` r11 is in at **+1.632 ± 0.759** and r12 is still running, and both of its registered predictions turned out to be broken rather than merely unmet (`notes/07` §5r) — prediction 1 asked for a frame-by-frame occupancy the cluster runs tidied away, and prediction 2's ±0.4 bound was borrowed from a different edge while this edge's own two no-water replicates sit **1.501 kcal/mol** apart. Judge it as two distributions, no-water (r1, r2, r3) against with-water (r11, r12), at a pooled scatter near 1.1 |
| **B2** | **Jan 15 scope — how many force fields × replicates?** | the deadline | **first real numbers in** (`notes/07` §5o). The plan's tier *ratio* is good (est. B/A 1.85 vs planned 1.83) but its absolute hours are optimistic by about a third: A_standard measured **2.314 h** over 7 honest runs against 1.75 h planned (+32%), B_extended complex leg alone **2.90 h** with the total est. 4.27 h against 3.2 h (+33%). The overrun tracks the **host, not the plan**: A_standard is 1.492 h on ada and 2.145 h on the desktop (both 4090) against 2.351 ± 0.176 h on syntax (A40, n=5), and the first complete C_heavy came in at **6.726 h on the desktop against 6.5 h planned — 3.5% over, not 32%**. So the question is **which machines January's runs sit on**: A40 work needs ×1.3 on every plan hour, 4090 work roughly ×1.0. Still confounded — one run per 4090 host, on different edges, and the C_heavy point is a charge bridge; `A_001__A_007` will give the first non-bridge C_heavy and the first on an A40 together **Measured again (`notes/07` §5z): the A40 penalty is tier-dependent, not a constant.** On syntax's A40, holding the host fixed, A_standard runs **1.34x** plan (2.351 ± 0.176 h vs 1.75, n=5) and C_heavy runs **1.52x** (9.883 h vs 6.5, n=1) — so the ×1.3 figure is an A_standard number and must not be carried to the heavy tiers. Budget C_heavy on an A40 at **1.5x plan** |

| ~~**B5**~~ | ~~**Preserve the MPS server log in 09h?**~~ | **DECIDED 2026-12-24: yes** | Done in `c7faaf3`. `cleanup()` now copies `CUDA_MPS_LOG_DIRECTORY` to `$ROOT/logs/mps/<jobid>_<taskid>/` before the `rm -rf "$MPS_ROOT"`; no simulation parameter changed, and the `rm` stays so `/tmp` does not fill. Copy logic tested standalone including the non-array fallback, pushed to gpfs, and verified live on syntax at the same commit. **Tier B attempt 4 is submitted as `505832`, held** (`JobHeldUser`, priority 0, consuming nothing) because the warden reports the user's own `prefold-uniform` arrays waiting for a GPU — it releases when a slot is genuinely free. If it fails again, the server-side log will be at `logs/mps/505832_1/` |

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

# Status

Generated 2026-12-24 15:39 by `scripts/10_status.py` from the files on disk. Do not edit: run the script.

**1 / 1080 production runs finished.** A run counts when it has a planned replicate number (1–5) and was made under the plan's current settings: switch count and length, equilibration length, state-B minimisation, frames taken after the first third, no pocket water placed.

## Results so far

ΔΔG is the mean over replicates in kcal/mol; ± is the error on that mean (the larger of the replicate standard error and the bootstrap error). *Last replicate moved* is how far the newest replicate shifted the mean; under 0.20 with at least 3 replicates the edge is settled. *Overlap* is the lowest run's forward/reverse work overlap, taking the largest of the three estimates; a warning needs all three under 0.01. *Triangles* is how many of the finished triangles through this edge close within 2σ.

| edge | FF | tier | replicates | ΔΔG | last replicate moved | replicates verdict | overlap | overlap warnings | triangles | GPU-h |
|---|---|---|---|---|---|---|---|---|---|---|
| `A_020__A_050` | `gaff2` | A_standard | 1/5 | +3.607 ± 0.224 | — | not judged (1 run) | 0.091 | 0 of 1 | — | 0.6 |

## Triangles

None of the 36 triangles has all three edges finished in one force field yet.

## Cost by tier

| tier | edges | runs finished | hours per run | left |
|---|---|---|---|---|
| A_standard | 57 | 1/570 | 1.95 (plan) | 1110 GPU-h |
| B_extended | 28 | 0/280 | 3.20 (plan) | 896 GPU-h |
| C_heavy | 23 | 0/230 | 6.50 (plan) | 1495 GPU-h |

## Running on this machine

- `A_001__A_017` `gaff2` r1

<details>
<summary><b>Not counted: 40 runs under earlier settings or made as protocol tests</b></summary>

Kept as evidence for the protocol decisions in `notes/04_evidence_and_verdicts.md`. Grouped by what sets them apart from the current plan; runs in one group share one protocol, runs in different groups do not and are never averaged together. *Earlier baseline* is the plan as it stood before 2026-12-24: 80 switches in tier A (now 100), no state-B minimisation, frames taken after the first 20 % (now a third). A run from before that day that does not record its frame discard used 20 %: the code had no other value.

| edge | FF | differs from the plan by | replicates | ΔΔG mean | SD | last moved | overlap warnings |
|---|---|---|---|---|---|---|---|
| `A_001__A_007` | `gaff2` | earlier baseline | r11 | -5.449 | — | — | 0 of 1 |
| `A_001__A_017` | `gaff2` | earlier baseline | r2 | -4.481 | — | — | 0 of 1 |
| `A_002__A_020` | `gaff2` | earlier baseline | r1, r2, r4, r5, r6, r7, r11, r12 | -0.686 | 0.187 | 0.011 | 0 of 8 |
| `A_002__A_020` | `gaff2` | test: state B minimised (a test at the time) | r8, r9 | -0.592 | 0.185 | 0.131 | 0 of 2 |
| `A_002__A_020` | `gaff2` | test: switch 200 ps (plan 50) | r13, r14 | -0.631 | 0.037 | 0.026 | 0 of 2 |
| `A_002__A_020` | `openff230` | earlier baseline | r1 | -0.339 | — | — | 0 of 1 |
| `A_002__A_050` | `gaff2` | earlier baseline | r1, r2 | +1.764 | 0.771 | 0.545 | 1 of 2 |
| `A_002__A_050` | `openff230` | earlier baseline | r1 | +2.204 | — | — | 0 of 1 |
| `A_005__A_029` | `gaff2` | earlier baseline | r1 | -4.070 | — | — | 0 of 1 |
| `A_005__A_029` | `openff230` | earlier baseline | r1 | -2.557 | — | — | 0 of 1 |
| `A_014__A_019` | `gaff2` | earlier baseline | r1 | -4.046 | — | — | 0 of 1 |
| `A_014__A_019` | `openff230` | earlier baseline | r1 | -2.854 | — | — | 0 of 1 |
| `A_014__A_046` | `gaff2` | earlier baseline | r1, r11 | -1.562 | 0.604 | 0.427 | 0 of 2 |
| `A_014__A_046` | `openff230` | earlier baseline | r1 | -2.756 | — | — | 1 of 1 |
| `A_018__A_035` | `gaff2` | earlier baseline | r1, r2, r3 | -1.493 | 0.798 | 0.157 | 0 of 3 |
| `A_018__A_035` | `gaff2` | test: pocket water placed at site C1 | r11, r12 | +0.429 | 1.701 | 1.203 | 0 of 2 |
| `A_019__A_046` | `gaff2` | earlier baseline | r1 | +0.999 | — | — | 1 of 1 |
| `A_019__A_046` | `openff230` | earlier baseline | r1 | -0.626 | — | — | 0 of 1 |
| `A_020__A_050` | `gaff2` | earlier baseline | r1, r4 | +2.288 | 0.569 | 0.402 | 0 of 2 |
| `A_020__A_050` | `gaff2` | test: complex equil 15.0 ns (plan 6) | r5, r6 | +0.395 | 2.699 | 1.908 | 1 of 2 |
| `A_020__A_050` | `gaff2` | test: state B minimised (a test at the time) | r7, r8 | +3.138 | 1.527 | 1.080 | 0 of 2 |
| `A_020__A_050` | `openff230` | earlier baseline | r1 | +1.821 | — | — | 0 of 1 |
| `A_029__A_033` | `gaff2` | test: state B minimised (a test at the time) | r7 | +2.481 | — | — | 1 of 1 |

</details>


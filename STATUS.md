# Status

Generated 2026-12-25 05:00 by `scripts/10_status.py` from the files on disk. Do not edit: run the script.

**38 / 1080 production runs finished.** A run counts when it has a planned replicate number (1–5) and was made under the plan's current settings: switch count and length, equilibration length, state-B minimisation, frames taken after the first third, no pocket water placed.

## Results so far

ΔΔG is the mean over replicates in kcal/mol; ± is the error on that mean (the larger of the replicate standard error and the bootstrap error). *Last replicate moved* is how far the newest replicate shifted the mean; under 0.20 with at least 3 replicates the edge is settled. *Overlap* is the lowest run's forward/reverse work overlap, taking the largest of the three estimates; a warning needs all three under 0.01. *Triangles* is how many of the finished triangles through this edge close within 2σ.

| edge | FF | tier | replicates | ΔΔG | last replicate moved | replicates verdict | overlap | overlap warnings | triangles | GPU-h |
|---|---|---|---|---|---|---|---|---|---|---|
| `A_001__A_017` | `gaff2` | A_standard | 1/5 | -4.316 ± 0.393 | — | not judged (1 run) | 0.014 | 0 of 1 | — | 1.1 |
| `A_002__A_020` | `gaff2` | A_standard | 1/5 | -0.825 ± 0.159 | — | not judged (1 run) | 0.279 | 0 of 1 | 0 of 1 | 1.1 |
| `A_002__A_023` | `gaff2` | A_standard | 1/5 | -0.975 ± 0.169 | — | not judged (1 run) | 0.183 | 0 of 1 | — | 2.1 |
| `A_002__A_050` | `gaff2` | A_standard | 1/5 | +3.576 ± 0.314 | — | not judged (1 run) | 0.064 | 0 of 1 | 0 of 1 | 1.6 |
| `A_004__A_040` | `gaff2` | A_standard | 1/5 | -0.588 ± 0.207 | — | not judged (1 run) | 0.171 | 0 of 1 | — | 3.0 |
| `A_005__A_029` | `gaff2` | A_standard | 1/5 | -4.008 ± 0.201 | — | not judged (1 run) | 0.115 | 0 of 1 | — | 2.5 |
| `A_005__A_033` | `gaff2` | A_standard | 1/5 | -4.324 ± 0.204 | — | not judged (1 run) | 0.213 | 0 of 1 | — | 3.4 |
| `A_005__A_034` | `gaff2` | A_standard | 1/5 | -3.910 ± 0.136 | — | not judged (1 run) | 0.274 | 0 of 1 | — | 2.5 |
| `A_006__A_009` | `gaff2` | A_standard | 1/5 | -0.024 ± 0.172 | — | not judged (1 run) | 0.184 | 0 of 1 | — | 3.2 |
| `A_007__A_014` | `gaff2` | A_standard | 1/5 | +1.025 ± 0.171 | — | not judged (1 run) | 0.283 | 0 of 1 | — | 2.8 |
| `A_008__A_051` | `gaff2` | A_standard | 1/5 | +0.048 ± 0.178 | — | not judged (1 run) | 0.195 | 0 of 1 | — | 1.5 |
| `A_010__A_038` | `gaff2` | A_standard | 1/5 | -2.428 ± 0.166 | — | not judged (1 run) | 0.169 | 0 of 1 | — | 2.0 |
| `A_014__A_019` | `gaff2` | A_standard | 1/5 | -3.963 ± 0.804 | — | not judged (1 run) | 0.003 | 1 of 1 | 0 of 1 | 2.7 |
| `A_014__A_046` | `gaff2` | A_standard | 1/5 | -0.370 ± 0.198 | — | not judged (1 run) | 0.201 | 0 of 1 | 0 of 1 | 2.9 |
| `A_015__A_020` | `gaff2` | A_standard | 1/5 | +1.200 ± 0.415 | — | not judged (1 run) | 0.041 | 0 of 1 | 1 of 2 | 2.3 |
| `A_015__A_042` | `gaff2` | A_standard | 1/5 | +0.060 ± 0.259 | — | not judged (1 run) | 0.083 | 0 of 1 | 0 of 1 | 1.9 |
| `A_015__A_044` | `gaff2` | A_standard | 1/5 | +0.939 ± 3.532 | — | not judged (1 run) | 0.002 | 1 of 1 | 1 of 1 | 2.7 |
| `A_016__A_020` | `gaff2` | A_standard | 1/5 | +0.148 ± 0.272 | — | not judged (1 run) | 0.291 | 0 of 1 | 1 of 1 | 2.8 |
| `A_016__A_026` | `gaff2` | A_standard | 1/5 | +0.939 ± 0.187 | — | not judged (1 run) | 0.107 | 0 of 1 | 1 of 1 | 3.0 |
| `A_018__A_033` | `gaff2` | A_standard | 1/5 | +0.913 ± 0.333 | — | not judged (1 run) | 0.023 | 0 of 1 | — | 1.9 |
| `A_018__A_034` | `gaff2` | A_standard | 1/5 | +0.100 ± 0.179 | — | not judged (1 run) | 0.198 | 0 of 1 | — | 1.6 |
| `A_018__A_052` | `gaff2` | A_standard | 1/5 | -0.170 ± 0.222 | — | not judged (1 run) | 0.237 | 0 of 1 | — | 2.5 |
| `A_019__A_046` | `gaff2` | A_standard | 1/5 | +0.667 ± 0.357 | — | not judged (1 run) | 0.079 | 0 of 1 | 0 of 1 | 2.6 |
| `A_020__A_026` | `gaff2` | A_standard | 1/5 | +0.982 ± 0.315 | — | not judged (1 run) | 0.043 | 0 of 1 | 1 of 1 | 2.5 |
| `A_020__A_028` | `gaff2` | A_standard | 1/5 | -0.189 ± 0.350 | — | not judged (1 run) | 0.032 | 0 of 1 | — | 2.7 |
| `A_020__A_042` | `gaff2` | A_standard | 1/5 | +3.282 ± 1.164 | — | not judged (1 run) | 0.001 | 1 of 1 | 0 of 1 | 1.8 |
| `A_020__A_044` | `gaff2` | A_standard | 1/5 | -1.609 ± 0.146 | — | not judged (1 run) | 0.296 | 0 of 1 | 1 of 1 | 3.1 |
| `A_020__A_050` | `gaff2` | A_standard | 2/5 | +3.184 ± 0.423 | 0.423 | not judged (2 runs) | 0.066 | 0 of 2 | 0 of 1 | 3.7 |
| `A_020__A_054` | `gaff2` | A_standard | 1/5 | -0.521 ± 0.177 | — | not judged (1 run) | 0.191 | 0 of 1 | — | 1.6 |
| `A_021__A_032` | `gaff2` | A_standard | 1/5 | +1.130 ± 0.237 | — | not judged (1 run) | 0.115 | 0 of 1 | — | 1.9 |
| `A_021__A_036` | `gaff2` | A_standard | 1/5 | +0.430 ± 0.176 | — | not judged (1 run) | 0.183 | 0 of 1 | — | 2.5 |
| `A_021__A_044` | `gaff2` | A_standard | 1/5 | -0.767 ± 0.518 | — | not judged (1 run) | 0.036 | 0 of 1 | — | 2.4 |
| `A_021__A_047` | `gaff2` | A_standard | 1/5 | +0.272 ± 0.276 | — | not judged (1 run) | 0.118 | 0 of 1 | — | 1.7 |
| `A_022_R__A_041_R` | `gaff2` | A_standard | 1/5 | +0.882 ± 0.274 | — | not judged (1 run) | 0.058 | 0 of 1 | — | 2.5 |
| `A_022_S__A_041_S` | `gaff2` | A_standard | 1/5 | +0.483 ± 0.252 | — | not judged (1 run) | 0.083 | 0 of 1 | — | 2.4 |
| `A_035__A_053_S` | `gaff2` | C_heavy | 1/5 | -0.174 ± 0.156 | — | not judged (1 run) | 0.234 | 0 of 1 | — | 3.7 |
| `A_052__A_052_q2` | `gaff2` | C_heavy | 1/5 | -3.891 ± 0.604 | — | not judged (1 run) | 0.040 | 0 of 1 | — | 4.0 |

## Triangles

| triangle | FF | sum of ΔΔG | σ | closes |
|---|---|---|---|---|
| A_015 – A_020 – A_042 | `gaff2` | +4.422 | 1.263 | **no** |
| A_014 – A_019 – A_046 | `gaff2` | -2.926 | 0.902 | **no** |
| A_002 – A_020 – A_050 | `gaff2` | -1.217 | 0.550 | **no** |
| A_016 – A_020 – A_026 | `gaff2` | +0.191 | 0.456 | yes |
| A_015 – A_020 – A_044 | `gaff2` | -1.348 | 3.559 | yes |

## Cost by tier

| tier | edges | runs finished | hours per run | left |
|---|---|---|---|---|
| A_standard | 57 | 36/570 | 2.34 (measured on 35) | 1251 GPU-h |
| B_extended | 28 | 0/280 | 3.20 (plan) | 896 GPU-h |
| C_heavy | 23 | 2/230 | 3.82 (measured on 2) | 871 GPU-h |

## Started, no result, no recent activity

A run directory without a summary that nothing has written to for 45 minutes. Either it failed or it is waiting its turn in a campaign.

- `A_035__A_053_R` `gaff2` r1 — 3 h idle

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


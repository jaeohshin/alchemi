# Status

Generated 2027-01-02 05:00 by `scripts/10_status.py` from the files on disk. Do not edit: run the script.

**276 / 1080 production runs finished.** A run counts when it has a planned replicate number (1–5) and was made under the plan's current settings: switch count and length, equilibration length, state-B minimisation, frames taken after the first third, no pocket water placed.

## Results so far

ΔΔG is the mean over replicates in kcal/mol; ± is the error on that mean (the larger of the replicate standard error and the bootstrap error). *Last replicate moved* is how far the newest replicate shifted the mean; under 0.20 with at least 3 replicates the edge is settled. *Overlap* is the lowest run's forward/reverse work overlap, taking the largest of the three estimates; a warning needs all three under 0.01. *Triangles* is how many of the finished triangles through this edge close within 2σ.

| edge | FF | tier | replicates | ΔΔG | last replicate moved | replicates verdict | overlap | overlap warnings | triangles | GPU-h |
|---|---|---|---|---|---|---|---|---|---|---|
| `A_001__A_007` | `gaff2` | C_heavy | 2/5 | -4.220 ± 0.556 | 0.555 | not judged (2 runs) | 0.001 | 1 of 2 | 0 of 1 | 20.0 |
| `A_001__A_007` | `openff230` | C_heavy | 2/5 | -1.972 ± 0.614 | 0.614 | not judged (2 runs) | 0.041 | 0 of 2 | 1 of 1 | 19.5 |
| `A_001__A_014` | `gaff2` | C_heavy | 1/5 | -0.108 ± 0.103 | — | not judged (1 run) | 0.375 | 0 of 1 | 0 of 1 | 7.1 |
| `A_001__A_014` | `openff230` | C_heavy | 1/5 | -0.454 ± 0.146 | — | not judged (1 run) | 0.192 | 0 of 1 | 1 of 1 | 13.0 |
| `A_001__A_017` | `gaff2` | A_standard | 1/5 | -4.316 ± 0.393 | — | not judged (1 run) | 0.014 | 0 of 1 | — | 1.1 |
| `A_001__A_017` | `openff230` | A_standard | 1/5 | -4.120 ± 0.233 | — | not judged (1 run) | 0.168 | 0 of 1 | — | 2.8 |
| `A_002__A_020` | `gaff2` | A_standard | 1/5 | -0.825 ± 0.159 | — | not judged (1 run) | 0.279 | 0 of 1 | 0 of 1 | 1.1 |
| `A_002__A_020` | `openff230` | A_standard | 1/5 | -0.261 ± 0.173 | — | not judged (1 run) | 0.181 | 0 of 1 | 1 of 1 | 2.6 |
| `A_002__A_023` | `gaff2` | A_standard | 1/5 | -0.975 ± 0.169 | — | not judged (1 run) | 0.183 | 0 of 1 | 0 of 1 | 2.1 |
| `A_002__A_023` | `openff230` | A_standard | 1/5 | +1.157 ± 0.184 | — | not judged (1 run) | 0.181 | 0 of 1 | 1 of 1 | 2.9 |
| `A_002__A_050` | `gaff2` | A_standard | 1/5 | +3.576 ± 0.314 | — | not judged (1 run) | 0.064 | 0 of 1 | 0 of 2 | 1.6 |
| `A_002__A_050` | `openff230` | A_standard | 1/5 | +1.527 ± 0.277 | — | not judged (1 run) | 0.042 | 0 of 1 | 2 of 2 | 2.6 |
| `A_004__A_012` | `gaff2` | B_extended | 2/5 | +0.899 ± 0.705 | 0.705 | not judged (2 runs) | 0.060 | 0 of 2 | 2 of 2 | 5.1 |
| `A_004__A_012` | `openff230` | B_extended | 2/5 | -0.499 ± 0.535 | 0.535 | not judged (2 runs) | 0.237 | 0 of 2 | 2 of 2 | 8.4 |
| `A_004__A_030` | `gaff2` | B_extended | 1/5 | -0.868 ± 0.377 | — | not judged (1 run) | 0.028 | 0 of 1 | 1 of 1 | 3.5 |
| `A_004__A_030` | `openff230` | B_extended | 1/5 | -0.069 ± 0.347 | — | not judged (1 run) | 0.109 | 0 of 1 | 1 of 1 | 4.7 |
| `A_004__A_040` | `gaff2` | A_standard | 1/5 | -0.588 ± 0.207 | — | not judged (1 run) | 0.171 | 0 of 1 | 1 of 1 | 3.0 |
| `A_004__A_040` | `openff230` | A_standard | 1/5 | -0.576 ± 0.170 | — | not judged (1 run) | 0.203 | 0 of 1 | 1 of 1 | 2.4 |
| `A_005__A_029` | `gaff2` | A_standard | 1/5 | -4.008 ± 0.201 | — | not judged (1 run) | 0.115 | 0 of 1 | 1 of 2 | 2.5 |
| `A_005__A_029` | `openff230` | A_standard | 1/5 | -3.198 ± 0.157 | — | not judged (1 run) | 0.207 | 0 of 1 | 2 of 2 | 2.8 |
| `A_005__A_033` | `gaff2` | A_standard | 1/5 | -4.324 ± 0.204 | — | not judged (1 run) | 0.213 | 0 of 1 | 0 of 1 | 3.4 |
| `A_005__A_033` | `openff230` | A_standard | 1/5 | -2.945 ± 0.229 | — | not judged (1 run) | 0.078 | 0 of 1 | 1 of 1 | 2.8 |
| `A_005__A_034` | `gaff2` | A_standard | 1/5 | -3.910 ± 0.136 | — | not judged (1 run) | 0.274 | 0 of 1 | 1 of 1 | 2.5 |
| `A_005__A_034` | `openff230` | A_standard | 1/5 | -3.224 ± 0.205 | — | not judged (1 run) | 0.100 | 0 of 1 | 1 of 1 | 2.8 |
| `A_006__A_009` | `gaff2` | A_standard | 1/5 | -0.024 ± 0.172 | — | not judged (1 run) | 0.184 | 0 of 1 | — | 3.2 |
| `A_006__A_009` | `openff230` | A_standard | 1/5 | -0.488 ± 0.165 | — | not judged (1 run) | 0.202 | 0 of 1 | — | 2.8 |
| `A_006__A_021` | `gaff2` | B_extended | 1/5 | -1.410 ± 0.225 | — | not judged (1 run) | 0.191 | 0 of 1 | 0 of 1 | 2.8 |
| `A_006__A_021` | `openff230` | B_extended | 1/5 | -1.754 ± 0.389 | — | not judged (1 run) | 0.040 | 0 of 1 | 1 of 1 | 4.9 |
| `A_006__A_032` | `gaff2` | B_extended | 1/5 | -3.286 ± 0.436 | — | not judged (1 run) | 0.077 | 0 of 1 | 0 of 1 | 4.1 |
| `A_006__A_032` | `openff230` | B_extended | 1/5 | -1.233 ± 0.599 | — | not judged (1 run) | 0.026 | 0 of 1 | 1 of 1 | 5.2 |
| `A_007__A_010` | `gaff2` | C_heavy | 1/5 | +1.453 ± 0.137 | — | not judged (1 run) | 0.219 | 0 of 1 | 1 of 1 | 6.0 |
| `A_007__A_010` | `openff230` | C_heavy | 1/5 | -0.571 ± 0.114 | — | not judged (1 run) | 0.268 | 0 of 1 | 0 of 1 | 13.2 |
| `A_007__A_014` | `gaff2` | A_standard | 1/5 | +1.025 ± 0.171 | — | not judged (1 run) | 0.283 | 0 of 1 | 1 of 2 | 2.8 |
| `A_007__A_014` | `openff230` | A_standard | 1/5 | +0.492 ± 0.168 | — | not judged (1 run) | 0.183 | 0 of 1 | 1 of 2 | 2.6 |
| `A_007__A_031` | `gaff2` | B_extended | 1/5 | -2.290 ± 0.227 | — | not judged (1 run) | 0.180 | 0 of 1 | 1 of 1 | 3.9 |
| `A_007__A_031` | `openff230` | B_extended | 1/5 | -0.954 ± 0.279 | — | not judged (1 run) | 0.023 | 0 of 1 | 1 of 1 | 4.9 |
| `A_007__A_037` | `gaff2` | B_extended | 1/5 | +0.602 ± 0.268 | — | not judged (1 run) | 0.154 | 0 of 1 | 1 of 1 | 2.7 |
| `A_007__A_037` | `openff230` | B_extended | 1/5 | +0.280 ± 0.324 | — | not judged (1 run) | 0.047 | 0 of 1 | 1 of 1 | 4.2 |
| `A_008__A_028` | `gaff2` | B_extended | 1/5 | -2.765 ± 0.205 | — | not judged (1 run) | 0.113 | 0 of 1 | 1 of 1 | 3.3 |
| `A_008__A_028` | `openff230` | B_extended | 1/5 | -0.810 ± 0.219 | — | not judged (1 run) | 0.096 | 0 of 1 | 1 of 1 | 4.5 |
| `A_008__A_044` | `gaff2` | B_extended | 1/5 | -1.532 ± 0.240 | — | not judged (1 run) | 0.174 | 0 of 1 | 1 of 1 | 3.8 |
| `A_008__A_044` | `openff230` | B_extended | 1/5 | -0.980 ± 0.768 | — | not judged (1 run) | 0.031 | 0 of 1 | 1 of 1 | 4.7 |
| `A_008__A_051` | `gaff2` | A_standard | 1/5 | +0.048 ± 0.178 | — | not judged (1 run) | 0.195 | 0 of 1 | — | 1.5 |
| `A_008__A_051` | `openff230` | A_standard | 1/5 | -0.177 ± 0.186 | — | not judged (1 run) | 0.244 | 0 of 1 | — | 3.1 |
| `A_009__A_036` | `gaff2` | B_extended | 1/5 | -0.547 ± 0.240 | — | not judged (1 run) | 0.130 | 0 of 1 | 0 of 1 | 4.1 |
| `A_009__A_036` | `openff230` | B_extended | 1/5 | -2.196 ± 0.245 | — | not judged (1 run) | 0.089 | 0 of 1 | 1 of 1 | 4.7 |
| `A_009__A_039` | `gaff2` | B_extended | 1/5 | -0.736 ± 0.265 | — | not judged (1 run) | 0.157 | 0 of 1 | 0 of 1 | 2.7 |
| `A_009__A_039` | `openff230` | B_extended | 1/5 | -0.925 ± 0.295 | — | not judged (1 run) | 0.145 | 0 of 1 | 1 of 1 | 5.0 |
| `A_010__A_014` | `gaff2` | C_heavy | 1/5 | -0.198 ± 0.166 | — | not judged (1 run) | 0.151 | 0 of 1 | 1 of 1 | 9.9 |
| `A_010__A_014` | `openff230` | C_heavy | 1/5 | +0.134 ± 0.118 | — | not judged (1 run) | 0.287 | 0 of 1 | 0 of 1 | 9.8 |
| `A_010__A_038` | `gaff2` | A_standard | 1/5 | -2.428 ± 0.166 | — | not judged (1 run) | 0.169 | 0 of 1 | — | 2.0 |
| `A_010__A_038` | `openff230` | A_standard | 1/5 | -0.452 ± 0.174 | — | not judged (1 run) | 0.144 | 0 of 1 | — | 3.1 |
| `A_012__A_030` | `gaff2` | B_extended | 2/5 | -2.484 ± 0.193 | 0.192 | not judged (2 runs) | 0.071 | 0 of 2 | 1 of 2 | 9.1 |
| `A_012__A_030` | `openff230` | B_extended | 2/5 | -0.676 ± 0.487 | 0.487 | not judged (2 runs) | 0.044 | 0 of 2 | 2 of 2 | 7.9 |
| `A_012__A_031` | `gaff2` | C_heavy | 1/5 | -4.467 ± 0.215 | — | not judged (1 run) | 0.143 | 0 of 1 | 0 of 1 | 8.4 |
| `A_012__A_031` | `openff230` | C_heavy | 1/5 | -2.624 ± 0.317 | — | not judged (1 run) | 0.023 | 0 of 1 | 1 of 1 | 9.9 |
| `A_012__A_040` | `gaff2` | B_extended | 1/5 | -1.410 ± 0.241 | — | not judged (1 run) | 0.130 | 0 of 1 | 1 of 1 | 3.7 |
| `A_012__A_040` | `openff230` | B_extended | 1/5 | -1.205 ± 0.282 | — | not judged (1 run) | 0.179 | 0 of 1 | 1 of 1 | 4.8 |
| `A_014__A_019` | `gaff2` | A_standard | 2/5 | -3.319 ± 0.645 | 0.644 | not judged (2 runs) | 0.003 | 2 of 2 | 0 of 1 | 6.1 |
| `A_014__A_019` | `openff230` | A_standard | 2/5 | -2.662 ± 0.358 | 0.358 | not judged (2 runs) | 0.037 | 0 of 2 | 0 of 1 | 5.7 |
| `A_014__A_044` | `gaff2` | B_extended | 2/5 | -2.231 ± 1.942 | 1.942 | not judged (2 runs) | 0.017 | 0 of 2 | — | 6.9 |
| `A_014__A_044` | `openff230` | B_extended | 2/5 | -2.414 ± 1.021 | 1.021 | not judged (2 runs) | 0.038 | 0 of 2 | — | 8.3 |
| `A_014__A_046` | `gaff2` | A_standard | 2/5 | -0.821 ± 0.451 | 0.451 | not judged (2 runs) | 0.153 | 0 of 2 | 0 of 1 | 6.2 |
| `A_014__A_046` | `openff230` | A_standard | 2/5 | -4.301 ± 0.556 | 0.073 | not judged (2 runs) | 0.001 | 2 of 2 | 0 of 1 | 5.7 |
| `A_015__A_020` | `gaff2` | A_standard | 2/5 | +0.307 ± 0.893 | 0.893 | not judged (2 runs) | 0.041 | 0 of 2 | 1 of 2 | 5.2 |
| `A_015__A_020` | `openff230` | A_standard | 2/5 | -1.189 ± 0.271 | 0.271 | not judged (2 runs) | 0.024 | 0 of 2 | 1 of 2 | 5.7 |
| `A_015__A_042` | `gaff2` | A_standard | 1/5 | +0.060 ± 0.259 | — | not judged (1 run) | 0.083 | 0 of 1 | 1 of 2 | 1.9 |
| `A_015__A_042` | `openff230` | A_standard | 1/5 | +0.342 ± 0.268 | — | not judged (1 run) | 0.087 | 0 of 1 | 1 of 2 | 2.8 |
| `A_015__A_044` | `gaff2` | A_standard | 2/5 | +1.167 ± 1.876 | 0.229 | not judged (2 runs) | 0.002 | 2 of 2 | 2 of 2 | 5.8 |
| `A_015__A_044` | `openff230` | A_standard | 2/5 | +0.223 ± 1.777 | 1.777 | not judged (2 runs) | 0.010 | 1 of 2 | 2 of 2 | 5.6 |
| `A_016__A_020` | `gaff2` | A_standard | 2/5 | +0.959 ± 0.811 | 0.811 | not judged (2 runs) | 0.155 | 0 of 2 | 1 of 1 | 5.7 |
| `A_016__A_020` | `openff230` | A_standard | 2/5 | -0.167 ± 1.728 | 1.728 | not judged (2 runs) | 0.001 | 1 of 2 | 1 of 1 | 5.3 |
| `A_016__A_026` | `gaff2` | A_standard | 1/5 | +0.939 ± 0.187 | — | not judged (1 run) | 0.107 | 0 of 1 | 1 of 1 | 3.0 |
| `A_016__A_026` | `openff230` | A_standard | 1/5 | +1.793 ± 0.273 | — | not judged (1 run) | 0.072 | 0 of 1 | 1 of 1 | 2.7 |
| `A_016__A_045` | `gaff2` | C_heavy | 2/5 | +1.463 ± 1.219 | 1.219 | not judged (2 runs) | 0.005 | 1 of 2 | — | 16.1 |
| `A_016__A_045` | `openff230` | C_heavy | 2/5 | +1.519 ± 1.502 | 1.502 | not judged (2 runs) | 0.002 | 1 of 2 | — | 19.7 |
| `A_017__A_019` | `gaff2` | C_heavy | 1/5 | -1.857 ± 0.185 | — | not judged (1 run) | 0.167 | 0 of 1 | — | 9.5 |
| `A_017__A_019` | `openff230` | C_heavy | 1/5 | -0.139 ± 0.157 | — | not judged (1 run) | 0.233 | 0 of 1 | — | 9.8 |
| `A_017__A_022_S` | `gaff2` | C_heavy | 1/5 | -1.073 ± 0.150 | — | not judged (1 run) | 0.180 | 0 of 1 | — | 9.6 |
| `A_017__A_022_S` | `openff230` | C_heavy | 1/5 | -1.049 ± 0.212 | — | not judged (1 run) | 0.050 | 0 of 1 | — | 10.2 |
| `A_018__A_033` | `gaff2` | A_standard | 2/5 | +0.323 ± 0.591 | 0.591 | not judged (2 runs) | 0.023 | 0 of 2 | 1 of 1 | 5.0 |
| `A_018__A_033` | `openff230` | A_standard | 2/5 | +1.890 ± 0.445 | 0.445 | not judged (2 runs) | 0.032 | 0 of 2 | 0 of 1 | 5.5 |
| `A_018__A_034` | `gaff2` | A_standard | 1/5 | +0.100 ± 0.179 | — | not judged (1 run) | 0.198 | 0 of 1 | — | 1.6 |
| `A_018__A_034` | `openff230` | A_standard | 1/5 | -0.342 ± 0.189 | — | not judged (1 run) | 0.192 | 0 of 1 | — | 3.2 |
| `A_018__A_035` | `gaff2` | C_heavy | 2/5 | +0.327 ± 0.929 | 0.929 | not judged (2 runs) | 0.051 | 0 of 2 | — | 19.7 |
| `A_018__A_035` | `openff230` | C_heavy | 2/5 | +0.587 ± 1.189 | 1.189 | not judged (2 runs) | 0.053 | 0 of 2 | — | 19.9 |
| `A_018__A_052` | `gaff2` | A_standard | 1/5 | -0.170 ± 0.222 | — | not judged (1 run) | 0.237 | 0 of 1 | 1 of 1 | 2.5 |
| `A_018__A_052` | `openff230` | A_standard | 1/5 | +0.476 ± 0.165 | — | not judged (1 run) | 0.196 | 0 of 1 | 0 of 1 | 2.8 |
| `A_019__A_038` | `gaff2` | C_heavy | 1/5 | +0.108 ± 0.178 | — | not judged (1 run) | 0.189 | 0 of 1 | — | 9.3 |
| `A_019__A_038` | `openff230` | C_heavy | 1/5 | -0.287 ± 0.118 | — | not judged (1 run) | 0.341 | 0 of 1 | — | 12.0 |
| `A_019__A_046` | `gaff2` | A_standard | 2/5 | +0.506 ± 0.338 | 0.161 | not judged (2 runs) | 0.013 | 0 of 2 | 0 of 1 | 6.3 |
| `A_019__A_046` | `openff230` | A_standard | 2/5 | +0.153 ± 0.366 | 0.215 | not judged (2 runs) | 0.005 | 1 of 2 | 0 of 1 | 5.5 |
| `A_020__A_025` | `gaff2` | B_extended | 2/5 | +1.456 ± 1.051 | 0.345 | not judged (2 runs) | 0.008 | 1 of 2 | — | 7.6 |
| `A_020__A_025` | `openff230` | B_extended | 2/5 | +1.470 ± 0.498 | 0.449 | not judged (2 runs) | 0.009 | 1 of 2 | — | 9.4 |
| `A_020__A_026` | `gaff2` | A_standard | 1/5 | +0.982 ± 0.315 | — | not judged (1 run) | 0.043 | 0 of 1 | 1 of 1 | 2.5 |
| `A_020__A_026` | `openff230` | A_standard | 1/5 | +1.757 ± 0.386 | — | not judged (1 run) | 0.155 | 0 of 1 | 1 of 1 | 3.1 |
| `A_020__A_028` | `gaff2` | A_standard | 1/5 | -0.189 ± 0.350 | — | not judged (1 run) | 0.032 | 0 of 1 | 0 of 1 | 2.7 |
| `A_020__A_028` | `openff230` | A_standard | 1/5 | +1.711 ± 0.402 | — | not judged (1 run) | 0.034 | 0 of 1 | 0 of 1 | 2.6 |
| `A_020__A_042` | `gaff2` | A_standard | 2/5 | +2.436 ± 0.846 | 0.846 | not judged (2 runs) | 0.001 | 2 of 2 | 0 of 2 | 5.0 |
| `A_020__A_042` | `openff230` | A_standard | 2/5 | +2.611 ± 0.257 | 0.257 | not judged (2 runs) | 0.115 | 0 of 2 | 1 of 2 | 5.0 |
| `A_020__A_044` | `gaff2` | A_standard | 2/5 | -1.689 ± 0.101 | 0.080 | not judged (2 runs) | 0.268 | 0 of 2 | 1 of 4 | 6.3 |
| `A_020__A_044` | `openff230` | A_standard | 2/5 | -0.560 ± 0.187 | 0.188 | not judged (2 runs) | 0.310 | 0 of 2 | 2 of 4 | 5.5 |
| `A_020__A_050` | `gaff2` | A_standard | 2/5 | +3.184 ± 0.423 | 0.423 | not judged (2 runs) | 0.066 | 0 of 2 | 0 of 2 | 3.7 |
| `A_020__A_050` | `openff230` | A_standard | 2/5 | +2.171 ± 0.197 | 0.045 | not judged (2 runs) | 0.029 | 0 of 2 | 1 of 2 | 5.1 |
| `A_020__A_054` | `gaff2` | A_standard | 1/5 | -0.521 ± 0.177 | — | not judged (1 run) | 0.191 | 0 of 1 | — | 1.6 |
| `A_020__A_054` | `openff230` | A_standard | 1/5 | -0.165 ± 0.152 | — | not judged (1 run) | 0.283 | 0 of 1 | — | 2.4 |
| `A_021__A_032` | `gaff2` | A_standard | 2/5 | +0.222 ± 0.908 | 0.908 | not judged (2 runs) | 0.040 | 0 of 2 | 1 of 3 | 5.1 |
| `A_021__A_032` | `openff230` | A_standard | 2/5 | +1.120 ± 0.226 | 0.226 | not judged (2 runs) | 0.024 | 0 of 2 | 1 of 3 | 5.6 |
| `A_021__A_036` | `gaff2` | A_standard | 1/5 | +0.430 ± 0.176 | — | not judged (1 run) | 0.183 | 0 of 1 | — | 2.5 |
| `A_021__A_036` | `openff230` | A_standard | 1/5 | -0.158 ± 0.146 | — | not judged (1 run) | 0.268 | 0 of 1 | — | 2.5 |
| `A_021__A_044` | `gaff2` | A_standard | 1/5 | -0.767 ± 0.518 | — | not judged (1 run) | 0.036 | 0 of 1 | 0 of 1 | 2.4 |
| `A_021__A_044` | `openff230` | A_standard | 1/5 | +0.404 ± 0.207 | — | not judged (1 run) | 0.147 | 0 of 1 | 0 of 1 | 2.5 |
| `A_021__A_047` | `gaff2` | A_standard | 1/5 | +0.272 ± 0.276 | — | not judged (1 run) | 0.118 | 0 of 1 | 1 of 1 | 1.7 |
| `A_021__A_047` | `openff230` | A_standard | 1/5 | +0.691 ± 0.209 | — | not judged (1 run) | 0.091 | 0 of 1 | 0 of 1 | 2.9 |
| `A_022_R__A_031` | `gaff2` | B_extended | 1/5 | -1.025 ± 0.192 | — | not judged (1 run) | 0.234 | 0 of 1 | 0 of 1 | 2.4 |
| `A_022_R__A_031` | `openff230` | B_extended | 1/5 | -0.746 ± 0.144 | — | not judged (1 run) | 0.403 | 0 of 1 | 0 of 1 | 5.5 |
| `A_022_R__A_041_R` | `gaff2` | A_standard | 1/5 | +0.882 ± 0.274 | — | not judged (1 run) | 0.058 | 0 of 1 | — | 2.5 |
| `A_022_R__A_041_R` | `openff230` | A_standard | 1/5 | +1.279 ± 0.213 | — | not judged (1 run) | 0.126 | 0 of 1 | — | 2.5 |
| `A_022_R__A_049` | `gaff2` | C_heavy | 1/5 | +2.928 ± 0.141 | — | not judged (1 run) | 0.438 | 0 of 1 | 0 of 1 | 8.4 |
| `A_022_R__A_049` | `openff230` | C_heavy | 1/5 | +3.188 ± 0.223 | — | not judged (1 run) | 0.105 | 0 of 1 | 0 of 1 | 8.8 |
| `A_022_S__A_031` | `gaff2` | B_extended | 1/5 | -2.029 ± 0.155 | — | not judged (1 run) | 0.248 | 0 of 1 | 0 of 1 | 3.8 |
| `A_022_S__A_031` | `openff230` | B_extended | 1/5 | -0.557 ± 0.176 | — | not judged (1 run) | 0.198 | 0 of 1 | 0 of 1 | 4.1 |
| `A_022_S__A_041_S` | `gaff2` | A_standard | 1/5 | +0.483 ± 0.252 | — | not judged (1 run) | 0.083 | 0 of 1 | — | 2.4 |
| `A_022_S__A_041_S` | `openff230` | A_standard | 1/5 | -0.612 ± 0.180 | — | not judged (1 run) | 0.228 | 0 of 1 | — | 2.7 |
| `A_022_S__A_049` | `gaff2` | C_heavy | 1/5 | +1.675 ± 0.216 | — | not judged (1 run) | 0.014 | 0 of 1 | 0 of 1 | 5.6 |
| `A_022_S__A_049` | `openff230` | C_heavy | 1/5 | +0.014 ± 0.178 | — | not judged (1 run) | 0.093 | 0 of 1 | 0 of 1 | 10.9 |
| `A_023__A_037` | `gaff2` | B_extended | 1/5 | -0.825 ± 0.159 | — | not judged (1 run) | 0.288 | 0 of 1 | — | 3.9 |
| `A_023__A_037` | `openff230` | B_extended | 1/5 | -0.382 ± 0.188 | — | not judged (1 run) | 0.192 | 0 of 1 | — | 4.3 |
| `A_023__A_050` | `gaff2` | A_standard | 1/5 | +0.980 ± 0.256 | — | not judged (1 run) | 0.062 | 0 of 1 | 0 of 1 | 2.9 |
| `A_023__A_050` | `openff230` | A_standard | 1/5 | +0.402 ± 0.191 | — | not judged (1 run) | 0.126 | 0 of 1 | 1 of 1 | 2.5 |
| `A_025__A_043` | `gaff2` | A_standard | 1/5 | -0.913 ± 0.224 | — | not judged (1 run) | 0.120 | 0 of 1 | — | 1.9 |
| `A_025__A_043` | `openff230` | A_standard | 1/5 | -0.163 ± 0.222 | — | not judged (1 run) | 0.114 | 0 of 1 | — | 2.7 |
| `A_025__A_046` | `gaff2` | B_extended | 1/5 | +0.719 ± 1.015 | — | not judged (1 run) | 0.021 | 0 of 1 | — | 4.2 |
| `A_025__A_046` | `openff230` | B_extended | 1/5 | +0.313 ± 0.401 | — | not judged (1 run) | 0.029 | 0 of 1 | — | 4.9 |
| `A_027__A_035` | `gaff2` | A_standard | 1/5 | +0.344 ± 0.274 | — | not judged (1 run) | 0.170 | 0 of 1 | 4 of 4 | 2.7 |
| `A_027__A_035` | `openff230` | A_standard | 1/5 | +0.258 ± 0.177 | — | not judged (1 run) | 0.159 | 0 of 1 | 4 of 4 | 2.6 |
| `A_027__A_048` | `gaff2` | A_standard | 2/5 | +2.042 ± 1.087 | 1.087 | not judged (2 runs) | 0.003 | 2 of 2 | 2 of 2 | 5.0 |
| `A_027__A_048` | `openff230` | A_standard | 2/5 | +1.601 ± 1.015 | 1.016 | not judged (2 runs) | 0.011 | 0 of 2 | 2 of 2 | 5.4 |
| `A_027__A_052_q2` | `gaff2` | B_extended | 2/5 | +8.108 ± 2.169 | 1.074 | not judged (2 runs) | 0.000 | 2 of 2 | 2 of 2 | 7.8 |
| `A_027__A_052_q2` | `openff230` | B_extended | 2/5 | +3.433 ± 0.837 | 0.837 | not judged (2 runs) | 0.002 | 1 of 2 | 2 of 2 | 13.6 |
| `A_027__A_053_R` | `gaff2` | C_heavy | 1/5 | +0.351 ± 0.160 | — | not judged (1 run) | 0.215 | 0 of 1 | 1 of 1 | 5.7 |
| `A_027__A_053_R` | `openff230` | C_heavy | 1/5 | +0.502 ± 0.161 | — | not judged (1 run) | 0.365 | 0 of 1 | 1 of 1 | 9.2 |
| `A_027__A_053_S` | `gaff2` | C_heavy | 1/5 | +0.382 ± 0.153 | — | not judged (1 run) | 0.244 | 0 of 1 | 1 of 1 | 9.2 |
| `A_027__A_053_S` | `openff230` | C_heavy | 1/5 | -0.492 ± 0.157 | — | not judged (1 run) | 0.307 | 0 of 1 | 1 of 1 | 12.1 |
| `A_027_q1__A_027` | `gaff2` | C_heavy | 2/5 | -7.909 ± 0.928 | 0.928 | not judged (2 runs) | 0.090 | 0 of 2 | — | 18.6 |
| `A_027_q1__A_027` | `openff230` | C_heavy | 2/5 | -3.566 ± 0.686 | 0.686 | not judged (2 runs) | 0.096 | 0 of 2 | — | 17.6 |
| `A_027_q1__A_029` | `gaff2` | A_standard | 1/5 | +0.746 ± 0.360 | — | not judged (1 run) | 0.036 | 0 of 1 | 1 of 1 | 2.5 |
| `A_027_q1__A_029` | `openff230` | A_standard | 1/5 | +0.946 ± 0.406 | — | not judged (1 run) | 0.056 | 0 of 1 | 1 of 1 | 2.7 |
| `A_027_q1__A_031` | `gaff2` | B_extended | 2/5 | -0.416 ± 1.585 | 0.985 | not judged (2 runs) | 0.000 | 2 of 2 | 1 of 1 | 6.6 |
| `A_027_q1__A_031` | `openff230` | B_extended | 2/5 | -0.992 ± 0.724 | 0.724 | not judged (2 runs) | 0.010 | 1 of 2 | 1 of 1 | 8.0 |
| `A_027_q1__A_034` | `gaff2` | A_standard | 2/5 | +0.625 ± 0.577 | 0.577 | not judged (2 runs) | 0.004 | 2 of 2 | 1 of 1 | 6.1 |
| `A_027_q1__A_034` | `openff230` | A_standard | 2/5 | +2.647 ± 2.951 | 0.384 | not judged (2 runs) | 0.000 | 2 of 2 | 1 of 1 | 5.7 |
| `A_027_q1__A_051` | `gaff2` | C_heavy | 1/5 | +0.777 ± 0.198 | — | not judged (1 run) | 0.113 | 0 of 1 | 0 of 1 | 8.3 |
| `A_027_q1__A_051` | `openff230` | C_heavy | 1/5 | +0.086 ± 0.174 | — | not judged (1 run) | 0.220 | 0 of 1 | 0 of 1 | 9.3 |
| `A_027_q1__A_054` | `gaff2` | A_standard | 1/5 | -1.133 ± 0.414 | — | not judged (1 run) | 0.025 | 0 of 1 | 1 of 2 | 2.7 |
| `A_027_q1__A_054` | `openff230` | A_standard | 1/5 | -0.158 ± 0.255 | — | not judged (1 run) | 0.059 | 0 of 1 | 1 of 2 | 2.5 |
| `A_028__A_044` | `gaff2` | A_standard | 1/5 | +0.705 ± 0.334 | — | not judged (1 run) | 0.105 | 0 of 1 | 1 of 3 | 2.4 |
| `A_028__A_044` | `openff230` | A_standard | 1/5 | +0.896 ± 0.244 | — | not judged (1 run) | 0.095 | 0 of 1 | 2 of 3 | 2.5 |
| `A_028__A_045` | `gaff2` | C_heavy | 2/5 | +0.845 ± 0.357 | 0.357 | not judged (2 runs) | 0.012 | 0 of 2 | 0 of 1 | 14.8 |
| `A_028__A_045` | `openff230` | C_heavy | 2/5 | +2.950 ± 1.358 | 1.359 | not judged (2 runs) | 0.001 | 1 of 2 | 1 of 1 | 22.6 |
| `A_029__A_033` | `gaff2` | A_standard | 2/5 | +3.896 ± 0.432 | 0.048 | not judged (2 runs) | 0.017 | 0 of 2 | 0 of 1 | 4.8 |
| `A_029__A_033` | `openff230` | A_standard | 2/5 | +0.388 ± 0.155 | 0.155 | not judged (2 runs) | 0.137 | 0 of 2 | 1 of 1 | 7.9 |
| `A_029__A_034` | `gaff2` | A_standard | 1/5 | +0.127 ± 0.128 | — | not judged (1 run) | 0.334 | 0 of 1 | 2 of 2 | 1.8 |
| `A_029__A_034` | `openff230` | A_standard | 1/5 | +0.586 ± 0.205 | — | not judged (1 run) | 0.099 | 0 of 1 | 2 of 2 | 2.6 |
| `A_030__A_031` | `gaff2` | C_heavy | 1/5 | -3.554 ± 0.389 | — | not judged (1 run) | 0.040 | 0 of 1 | 0 of 1 | 8.1 |
| `A_030__A_031` | `openff230` | C_heavy | 1/5 | -1.862 ± 0.184 | — | not judged (1 run) | 0.153 | 0 of 1 | 1 of 1 | 8.7 |
| `A_031__A_037` | `gaff2` | A_standard | 1/5 | +2.139 ± 0.259 | — | not judged (1 run) | 0.157 | 0 of 1 | 1 of 1 | 2.5 |
| `A_031__A_037` | `openff230` | A_standard | 1/5 | +1.647 ± 0.130 | — | not judged (1 run) | 0.215 | 0 of 1 | 1 of 1 | 3.2 |
| `A_031__A_049` | `gaff2` | C_heavy | 2/5 | +5.435 ± 0.134 | 0.134 | not judged (2 runs) | 0.167 | 0 of 2 | 0 of 2 | 18.1 |
| `A_031__A_049` | `openff230` | C_heavy | 1/5 | +3.102 ± 0.292 | — | not judged (1 run) | 0.031 | 0 of 1 | 0 of 2 | 11.1 |
| `A_031__A_054` | `gaff2` | A_standard | 1/5 | +0.598 ± 0.340 | — | not judged (1 run) | 0.070 | 0 of 1 | 1 of 1 | 2.4 |
| `A_031__A_054` | `openff230` | A_standard | 1/5 | +0.514 ± 0.201 | — | not judged (1 run) | 0.106 | 0 of 1 | 1 of 1 | 2.6 |
| `A_032__A_044` | `gaff2` | A_standard | 1/5 | +2.419 ± 0.210 | — | not judged (1 run) | 0.120 | 0 of 1 | 0 of 1 | 2.4 |
| `A_032__A_044` | `openff230` | A_standard | 1/5 | +3.031 ± 0.247 | — | not judged (1 run) | 0.160 | 0 of 1 | 0 of 1 | 3.0 |
| `A_032__A_047` | `gaff2` | A_standard | 1/5 | +1.209 ± 0.158 | — | not judged (1 run) | 0.244 | 0 of 1 | 1 of 1 | 1.9 |
| `A_032__A_047` | `openff230` | A_standard | 1/5 | +1.659 ± 0.171 | — | not judged (1 run) | 0.208 | 0 of 1 | 0 of 1 | 3.2 |
| `A_033__A_048` | `gaff2` | C_heavy | 2/5 | -2.712 ± 0.326 | 0.231 | not judged (2 runs) | 0.096 | 0 of 2 | — | 19.9 |
| `A_033__A_048` | `openff230` | C_heavy | 1/5 | -0.160 ± 0.554 | — | not judged (1 run) | 0.050 | 0 of 1 | — | 9.3 |
| `A_033__A_052` | `gaff2` | A_standard | 1/5 | -0.053 ± 0.145 | — | not judged (1 run) | 0.257 | 0 of 1 | 1 of 1 | 1.9 |
| `A_033__A_052` | `openff230` | A_standard | 1/5 | +1.840 ± 0.179 | — | not judged (1 run) | 0.170 | 0 of 1 | 0 of 1 | 3.1 |
| `A_035__A_048` | `gaff2` | A_standard | 2/5 | +1.502 ± 1.517 | 0.407 | not judged (2 runs) | 0.000 | 2 of 2 | 2 of 2 | 5.9 |
| `A_035__A_048` | `openff230` | A_standard | 2/5 | +3.569 ± 1.052 | 1.051 | not judged (2 runs) | 0.009 | 1 of 2 | 2 of 2 | 5.6 |
| `A_035__A_052_q2` | `gaff2` | A_standard | 2/5 | +5.708 ± 15.280 | 1.554 | not judged (2 runs) | 0.000 | 2 of 2 | 2 of 2 | 6.5 |
| `A_035__A_052_q2` | `openff230` | A_standard | 2/5 | +5.472 ± 2.338 | 1.048 | not judged (2 runs) | 0.000 | 2 of 2 | 2 of 2 | 10.6 |
| `A_035__A_053_R` | `gaff2` | C_heavy | 1/5 | +0.024 ± 0.160 | — | not judged (1 run) | 0.188 | 0 of 1 | 1 of 1 | 5.9 |
| `A_035__A_053_R` | `openff230` | C_heavy | 1/5 | +0.153 ± 0.133 | — | not judged (1 run) | 0.206 | 0 of 1 | 1 of 1 | 9.4 |
| `A_035__A_053_S` | `gaff2` | C_heavy | 1/5 | -0.174 ± 0.156 | — | not judged (1 run) | 0.234 | 0 of 1 | 1 of 1 | 3.7 |
| `A_035__A_053_S` | `openff230` | C_heavy | 1/5 | -0.566 ± 0.182 | — | not judged (1 run) | 0.134 | 0 of 1 | 1 of 1 | 9.8 |
| `A_036__A_039` | `gaff2` | A_standard | 1/5 | -1.011 ± 0.190 | — | not judged (1 run) | 0.156 | 0 of 1 | 0 of 1 | 2.8 |
| `A_036__A_039` | `openff230` | A_standard | 1/5 | +0.889 ± 0.166 | — | not judged (1 run) | 0.206 | 0 of 1 | 1 of 1 | 3.0 |
| `A_036__A_043` | `gaff2` | B_extended | 1/5 | +0.698 ± 0.322 | — | not judged (1 run) | 0.045 | 0 of 1 | — | 2.6 |
| `A_036__A_043` | `openff230` | B_extended | 1/5 | +1.355 ± 0.641 | — | not judged (1 run) | 0.014 | 0 of 1 | — | 4.6 |
| `A_038__A_041_R` | `gaff2` | B_extended | 1/5 | -0.002 ± 0.508 | — | not judged (1 run) | 0.026 | 0 of 1 | — | 4.3 |
| `A_038__A_041_R` | `openff230` | B_extended | 1/5 | -1.276 ± 0.561 | — | not judged (1 run) | 0.012 | 0 of 1 | — | 4.6 |
| `A_038__A_041_S` | `gaff2` | B_extended | 1/5 | +0.158 ± 0.248 | — | not judged (1 run) | 0.060 | 0 of 1 | — | 2.6 |
| `A_038__A_041_S` | `openff230` | B_extended | 1/5 | -0.978 ± 0.299 | — | not judged (1 run) | 0.050 | 0 of 1 | — | 5.2 |
| `A_039__A_047` | `gaff2` | A_standard | 1/5 | +0.566 ± 0.159 | — | not judged (1 run) | 0.276 | 0 of 1 | — | 1.5 |
| `A_039__A_047` | `openff230` | A_standard | 1/5 | +0.380 ± 0.160 | — | not judged (1 run) | 0.175 | 0 of 1 | — | 2.9 |
| `A_041_R__A_054` | `gaff2` | B_extended | 1/5 | -0.961 ± 0.198 | — | not judged (1 run) | 0.170 | 0 of 1 | — | 3.7 |
| `A_041_R__A_054` | `openff230` | B_extended | 1/5 | +0.053 ± 0.173 | — | not judged (1 run) | 0.295 | 0 of 1 | — | 5.3 |
| `A_041_S__A_054` | `gaff2` | B_extended | 1/5 | -1.974 ± 0.174 | — | not judged (1 run) | 0.205 | 0 of 1 | — | 3.6 |
| `A_041_S__A_054` | `openff230` | B_extended | 1/5 | -0.292 ± 0.168 | — | not judged (1 run) | 0.285 | 0 of 1 | — | 4.0 |
| `A_042__A_044` | `gaff2` | A_standard | 1/5 | -1.692 ± 0.276 | — | not judged (1 run) | 0.032 | 0 of 1 | 1 of 2 | 2.4 |
| `A_042__A_044` | `openff230` | A_standard | 1/5 | -2.634 ± 0.403 | — | not judged (1 run) | 0.022 | 0 of 1 | 2 of 2 | 3.3 |
| `A_043__A_054` | `gaff2` | B_extended | 1/5 | -2.141 ± 0.452 | — | not judged (1 run) | 0.029 | 0 of 1 | — | 3.6 |
| `A_043__A_054` | `openff230` | B_extended | 1/5 | -1.353 ± 0.335 | — | not judged (1 run) | 0.062 | 0 of 1 | — | 3.8 |
| `A_044__A_045` | `gaff2` | B_extended | 1/5 | +1.931 ± 0.487 | — | not judged (1 run) | 0.026 | 0 of 1 | 0 of 1 | 3.7 |
| `A_044__A_045` | `openff230` | B_extended | 1/5 | +4.316 ± 0.532 | — | not judged (1 run) | 0.025 | 0 of 1 | 1 of 1 | 5.8 |
| `A_044__A_050` | `gaff2` | A_standard | 1/5 | +1.546 ± 0.211 | — | not judged (1 run) | 0.131 | 0 of 1 | 0 of 1 | 2.4 |
| `A_044__A_050` | `openff230` | A_standard | 1/5 | +0.674 ± 0.432 | — | not judged (1 run) | 0.046 | 0 of 1 | 0 of 1 | 3.3 |
| `A_048__A_052_q2` | `gaff2` | A_standard | 2/5 | +1.862 ± 1.489 | 1.489 | not judged (2 runs) | 0.005 | 1 of 2 | 2 of 2 | 5.5 |
| `A_048__A_052_q2` | `openff230` | A_standard | 2/5 | +1.930 ± 0.274 | 0.221 | not judged (2 runs) | 0.034 | 0 of 2 | 2 of 2 | 5.8 |
| `A_051__A_054` | `gaff2` | B_extended | 1/5 | -3.057 ± 0.272 | — | not judged (1 run) | 0.186 | 0 of 1 | 0 of 1 | 2.4 |
| `A_051__A_054` | `openff230` | B_extended | 1/5 | -2.228 ± 0.512 | — | not judged (1 run) | 0.015 | 0 of 1 | 0 of 1 | 5.7 |
| `A_052__A_052_q2` | `gaff2` | C_heavy | 2/5 | -3.796 ± 0.454 | 0.095 | not judged (2 runs) | 0.040 | 0 of 2 | — | 13.7 |
| `A_052__A_052_q2` | `openff230` | C_heavy | 2/5 | -2.641 ± 0.254 | 0.246 | not judged (2 runs) | 0.105 | 0 of 2 | — | 26.3 |

## Triangles

| triangle | FF | sum of ΔΔG | σ | closes |
|---|---|---|---|---|
| A_021 – A_032 – A_044 | `openff230` | +3.747 | 0.394 | **no** |
| A_002 – A_023 – A_050 | `gaff2` | -3.571 | 0.439 | **no** |
| A_005 – A_029 – A_033 | `gaff2` | +4.212 | 0.518 | **no** |
| A_020 – A_044 – A_050 | `gaff2` | -3.327 | 0.483 | **no** |
| A_022_S – A_031 – A_049 | `openff230` | +2.531 | 0.385 | **no** |
| A_018 – A_033 – A_052 | `openff230` | +3.255 | 0.507 | **no** |
| A_020 – A_028 – A_044 | `openff230` | +3.168 | 0.506 | **no** |
| A_021 – A_032 – A_047 | `openff230` | +2.088 | 0.352 | **no** |
| A_022_S – A_031 – A_049 | `gaff2` | +1.731 | 0.298 | **no** |
| A_022_R – A_031 – A_049 | `gaff2` | +1.482 | 0.273 | **no** |
| A_001 – A_007 – A_014 | `gaff2` | -3.087 | 0.591 | **no** |
| A_020 – A_028 – A_044 | `gaff2` | +2.205 | 0.494 | **no** |
| A_020 – A_044 – A_050 | `openff230` | -2.058 | 0.510 | **no** |
| A_007 – A_010 – A_014 | `openff230` | -0.929 | 0.235 | **no** |
| A_027_q1 – A_051 – A_054 | `openff230` | -1.984 | 0.598 | **no** |
| A_012 – A_030 – A_031 | `gaff2` | -1.571 | 0.485 | **no** |
| A_021 – A_032 – A_044 | `gaff2` | +3.408 | 1.066 | **no** |
| A_020 – A_042 – A_044 | `gaff2` | +2.433 | 0.896 | **no** |
| A_028 – A_044 – A_045 | `gaff2` | +1.791 | 0.690 | **no** |
| A_014 – A_019 – A_046 | `openff230` | +1.792 | 0.756 | **no** |
| A_015 – A_020 – A_042 | `openff230` | +1.080 | 0.460 | **no** |
| A_014 – A_019 – A_046 | `gaff2` | -1.992 | 0.857 | **no** |
| A_002 – A_020 – A_050 | `gaff2` | -1.217 | 0.550 | **no** |
| A_027_q1 – A_051 – A_054 | `gaff2` | -1.147 | 0.533 | **no** |
| A_015 – A_020 – A_042 | `gaff2` | +2.683 | 1.257 | **no** |
| A_022_R – A_031 – A_049 | `openff230` | -0.832 | 0.395 | **no** |
| A_006 – A_021 – A_032 | `gaff2` | +2.098 | 1.032 | **no** |
| A_009 – A_036 – A_039 | `gaff2` | -0.822 | 0.405 | **no** |
| A_005 – A_029 – A_034 | `openff230` | +0.612 | 0.330 | yes |
| A_004 – A_012 – A_040 | `openff230` | -1.128 | 0.628 | yes |
| A_007 – A_031 – A_037 | `gaff2` | -0.753 | 0.436 | yes |
| A_001 – A_007 – A_014 | `openff230` | -1.026 | 0.653 | yes |
| A_028 – A_044 – A_045 | `openff230` | +2.261 | 1.479 | yes |
| A_027 – A_035 – A_048 | `openff230` | +2.225 | 1.473 | yes |
| A_027 – A_048 – A_052_q2 | `gaff2` | -4.204 | 2.847 | yes |
| A_015 – A_042 – A_044 | `gaff2` | -2.800 | 1.914 | yes |
| A_004 – A_012 – A_030 | `openff230` | -1.107 | 0.802 | yes |
| A_015 – A_042 – A_044 | `openff230` | -2.515 | 1.842 | yes |
| A_008 – A_028 – A_044 | `openff230` | +1.066 | 0.835 | yes |
| A_015 – A_020 – A_044 | `gaff2` | -2.550 | 2.080 | yes |
| A_021 – A_032 – A_047 | `gaff2` | +1.159 | 0.962 | yes |
| A_008 – A_028 – A_044 | `gaff2` | -0.528 | 0.460 | yes |
| A_016 – A_020 – A_026 | `gaff2` | +1.002 | 0.890 | yes |
| A_015 – A_020 – A_044 | `openff230` | -1.973 | 1.807 | yes |
| A_020 – A_042 – A_044 | `openff230` | +0.537 | 0.513 | yes |
| A_002 – A_020 – A_050 | `openff230` | +0.383 | 0.381 | yes |
| A_007 – A_031 – A_037 | `openff230` | +0.413 | 0.447 | yes |
| A_027 – A_035 – A_052_q2 | `openff230` | +2.296 | 2.490 | yes |
| A_009 – A_036 – A_039 | `openff230` | -0.382 | 0.418 | yes |
| A_004 – A_012 – A_030 | `gaff2` | -0.717 | 0.822 | yes |
| A_007 – A_010 – A_014 | `gaff2` | +0.230 | 0.275 | yes |
| A_006 – A_021 – A_032 | `openff230` | +0.599 | 0.749 | yes |
| A_027_q1 – A_031 – A_054 | `gaff2` | +1.315 | 1.673 | yes |
| A_018 – A_033 – A_052 | `gaff2` | +0.440 | 0.648 | yes |
| A_027 – A_035 – A_053_S | `openff230` | +0.184 | 0.298 | yes |
| A_027 – A_035 – A_053_S | `gaff2` | -0.212 | 0.350 | yes |
| A_005 – A_029 – A_033 | `openff230` | +0.135 | 0.318 | yes |
| A_027_q1 – A_031 – A_054 | `openff230` | -0.320 | 0.793 | yes |
| A_027_q1 – A_029 – A_034 | `openff230` | -1.115 | 2.986 | yes |
| A_027_q1 – A_029 – A_034 | `gaff2` | +0.248 | 0.692 | yes |
| A_027 – A_035 – A_053_R | `openff230` | -0.091 | 0.274 | yes |
| A_035 – A_048 – A_052_q2 | `gaff2` | -2.344 | 15.427 | yes |
| A_012 – A_030 – A_031 | `openff230` | +0.086 | 0.610 | yes |
| A_027 – A_035 – A_052_q2 | `gaff2` | -2.056 | 15.436 | yes |
| A_016 – A_020 – A_026 | `openff230` | -0.203 | 1.792 | yes |
| A_005 – A_029 – A_034 | `gaff2` | +0.029 | 0.274 | yes |
| A_027 – A_035 – A_048 | `gaff2` | -0.196 | 1.886 | yes |
| A_004 – A_012 – A_040 | `gaff2` | +0.077 | 0.773 | yes |
| A_002 – A_023 – A_050 | `openff230` | +0.032 | 0.383 | yes |
| A_027 – A_048 – A_052_q2 | `openff230` | +0.098 | 1.344 | yes |
| A_027 – A_035 – A_053_R | `gaff2` | +0.017 | 0.355 | yes |
| A_035 – A_048 – A_052_q2 | `openff230` | +0.027 | 2.578 | yes |

## Cost by tier

| tier | edges | runs finished | hours per run | left |
|---|---|---|---|---|
| A_standard | 57 | 148/570 | 2.71 (measured on 147) | 1143 GPU-h |
| B_extended | 28 | 68/280 | 4.15 (measured on 67) | 879 GPU-h |
| C_heavy | 23 | 60/230 | 9.35 (measured on 59) | 1590 GPU-h |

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


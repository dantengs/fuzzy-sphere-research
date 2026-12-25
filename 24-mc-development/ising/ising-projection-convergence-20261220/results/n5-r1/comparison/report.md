# N=5 projection convergence

Overall: **FAIL**. Enlargement permitted: **no**.

All independent repeats and both halves remain separate. Deep convergence uses every pair among beta 0.16, 0.32 and 0.64, plus exact Ritz offsets and sector-minimum agreement; a flat early interval is insufficient.

| Point | Passed rows / total | Failed required changes | Result | Failed gates |
|---|---|---|---|---|
| 0 | 77/360 | 356 | FAIL | local, energy_ritz_depth, independent_changes, gap_ritz_depth, matrix, energy_minimum, gap_finite, energy_finite, gap_minimum |
| 1 | 85/360 | 371 | FAIL | local, energy_ritz_depth, independent_changes, gap_ritz_depth, matrix, energy_minimum, gap_minimum, energy_finite, gap_finite |
| 2 | 89/360 | 359 | FAIL | local, energy_ritz_depth, independent_changes, gap_ritz_depth, energy_minimum, gap_minimum, energy_finite, gap_finite, matrix |
| 3 | 70/360 | 389 | FAIL | local, independent_changes, matrix, energy_finite, energy_ritz_depth, gap_ritz_depth, energy_minimum, gap_finite, gap_minimum |
| 4 | 77/360 | 362 | FAIL | local, energy_finite, independent_changes, energy_ritz_depth, gap_ritz_depth, matrix, energy_minimum, gap_finite, gap_minimum |
| 5 | 80/360 | 385 | FAIL | local, independent_changes, energy_finite, energy_ritz_depth, gap_ritz_depth, matrix, energy_minimum, gap_finite, gap_minimum |
| 6 | 69/360 | 374 | FAIL | local, independent_changes, energy_ritz_depth, gap_ritz_depth, matrix, energy_finite, energy_minimum, gap_finite, gap_minimum |
| 7 | 76/360 | 370 | FAIL | local, independent_changes, energy_ritz_depth, gap_ritz_depth, matrix, energy_finite, gap_minimum, energy_minimum, gap_finite |
| 8 | 77/360 | 377 | FAIL | local, independent_changes, gap_finite, energy_ritz_depth, gap_ritz_depth, matrix, energy_finite, energy_minimum, gap_minimum |

| Point | Beta | Full rows | Finite-target failures | Exact Ritz-depth failures | Minimum failures |
|---|---|---|---|---|---|
| 0 | 0.04 | 24 | 0 | 0 | 0 |
| 0 | 0.08 | 24 | 0 | 0 | 0 |
| 0 | 0.16 | 24 | 12 | 24 | 17 |
| 0 | 0.32 | 24 | 23 | 0 | 23 |
| 0 | 0.64 | 24 | 23 | 0 | 23 |
| 1 | 0.04 | 24 | 0 | 0 | 0 |
| 1 | 0.08 | 24 | 0 | 0 | 0 |
| 1 | 0.16 | 24 | 12 | 24 | 22 |
| 1 | 0.32 | 24 | 21 | 12 | 22 |
| 1 | 0.64 | 24 | 23 | 0 | 23 |
| 2 | 0.04 | 24 | 0 | 0 | 0 |
| 2 | 0.08 | 24 | 0 | 0 | 0 |
| 2 | 0.16 | 24 | 14 | 24 | 23 |
| 2 | 0.32 | 24 | 21 | 18 | 21 |
| 2 | 0.64 | 24 | 24 | 0 | 24 |
| 3 | 0.04 | 24 | 0 | 0 | 0 |
| 3 | 0.08 | 24 | 1 | 0 | 0 |
| 3 | 0.16 | 24 | 19 | 24 | 18 |
| 3 | 0.32 | 24 | 22 | 0 | 22 |
| 3 | 0.64 | 24 | 23 | 0 | 23 |
| 4 | 0.04 | 24 | 0 | 0 | 0 |
| 4 | 0.08 | 24 | 2 | 0 | 0 |
| 4 | 0.16 | 24 | 12 | 24 | 19 |
| 4 | 0.32 | 24 | 23 | 0 | 23 |
| 4 | 0.64 | 24 | 23 | 0 | 23 |
| 5 | 0.04 | 24 | 0 | 0 | 0 |
| 5 | 0.08 | 24 | 2 | 0 | 0 |
| 5 | 0.16 | 24 | 17 | 24 | 24 |
| 5 | 0.32 | 24 | 20 | 0 | 21 |
| 5 | 0.64 | 24 | 24 | 0 | 24 |
| 6 | 0.04 | 24 | 0 | 0 | 0 |
| 6 | 0.08 | 24 | 0 | 0 | 0 |
| 6 | 0.16 | 24 | 13 | 18 | 12 |
| 6 | 0.32 | 24 | 23 | 0 | 22 |
| 6 | 0.64 | 24 | 21 | 0 | 21 |
| 7 | 0.04 | 24 | 0 | 0 | 0 |
| 7 | 0.08 | 24 | 0 | 0 | 0 |
| 7 | 0.16 | 24 | 10 | 24 | 15 |
| 7 | 0.32 | 24 | 22 | 0 | 22 |
| 7 | 0.64 | 24 | 24 | 0 | 24 |
| 8 | 0.04 | 24 | 0 | 0 | 0 |
| 8 | 0.08 | 24 | 1 | 0 | 0 |
| 8 | 0.16 | 24 | 18 | 24 | 23 |
| 8 | 0.32 | 24 | 22 | 0 | 22 |
| 8 | 0.64 | 24 | 21 | 0 | 21 |

comparison.csv preserves all energies, joint gap SE, signed finite/minimum differences, exact Ritz offsets and diagnostics. matrices.csv includes every G/K coordinate for every group; only full-group matrix gates are required. changes.csv retains descriptive early beta changes and every required independent comparison. gates.json records missing/failed inputs and the verdict.

These engineering thresholds do not exclude unseen rare tails or establish CFT data. A gap is a signed difference from L0+, not a claim that L0+ is the global ground.

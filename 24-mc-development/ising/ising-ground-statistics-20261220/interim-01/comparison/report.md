# N5 single-boundary ground projection

Study: **FAIL**.

All 288 tasks, first/second/full groups and both 128/256 block statistics are retained. Comparisons use 256 blocks. Missing and nonfinite values remain blank in CSV or null in JSON, never zero. Finite-time and global ground targets, trial support and reference uncertainties are separate.

| Point | Passed block-observable rows / total | Failed contrasts | Failed spread | Result | Failed checks |
|---|---|---|---|---|---|
| 0 | 304/384 | 36 | 2 | FAIL | contrasts, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground, spread |
| 1 | 296/384 | 36 | 3 | FAIL | spread, contrasts, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground |
| 2 | 292/384 | 46 | 4 | FAIL | contrasts, spread, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground |
| 3 | 304/384 | 36 | 2 | FAIL | contrasts, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground, spread |
| 4 | 304/384 | 36 | 2 | FAIL | contrasts, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground, spread |
| 5 | 292/384 | 46 | 4 | FAIL | contrasts, spread, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground |
| 6 | 304/384 | 36 | 2 | FAIL | contrasts, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground, spread |
| 7 | 304/384 | 36 | 2 | FAIL | contrasts, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground, spread |
| 8 | 280/384 | 37 | 5 | FAIL | spread, contrasts, files, acceptance, numerical, finite_statistics, mixing, positive_denominators, phase, block_stability, precision, bias, deletion, finite, ground |

comparison.csv contains E, x, joint phase ratios, uncertainties, bias/deletion diagnostics, autocorrelation/ESS and every gate. references.csv retains global multiplicity, q support bounds, residuals and target uncertainties. changes.csv includes all start/warmup, half, dt and depth pairs; earlier depth comparisons are descriptive. spread.csv retains four-chain sample SD and RMS internal SE. No chain is pooled, and a passing contrast cannot override a failed local or reference gate. Reference uncertainty formulas are numerical consistency diagnostics, not rigorous accuracy or exact-degeneracy certificates.

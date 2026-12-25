# N5 single-boundary ground projection

Study: **FAIL**.

All 288 tasks, first/second/full groups and both 128/256 block statistics are retained. Comparisons use 256 blocks. Missing and nonfinite values remain blank in CSV or null in JSON, never zero. Finite-time and global ground targets, trial support and reference uncertainties are separate.

| Point | Passed block-observable rows / total | Failed contrasts | Failed spread | Result | Failed checks |
|---|---|---|---|---|---|
| 0 | 166/384 | 32 | 0 | FAIL | precision, contrasts, finite, deletion, ground |
| 1 | 134/384 | 41 | 1 | FAIL | precision, contrasts, block_stability, finite, ground, spread |
| 2 | 122/384 | 43 | 0 | FAIL | precision, contrasts, finite, ground |
| 3 | 192/384 | 31 | 0 | FAIL | precision, contrasts, finite, ground |
| 4 | 186/384 | 37 | 0 | FAIL | precision, contrasts, finite, ground |
| 5 | 154/384 | 36 | 0 | FAIL | precision, contrasts, finite, ground |
| 6 | 192/384 | 20 | 0 | FAIL | precision, finite, contrasts, ground |
| 7 | 194/384 | 20 | 0 | FAIL | precision, contrasts, finite, ground |
| 8 | 192/384 | 24 | 0 | FAIL | precision, contrasts, finite, ground, deletion |

comparison.csv contains E, x, joint phase ratios, uncertainties, bias/deletion diagnostics, autocorrelation/ESS and every gate. references.csv retains global multiplicity, q support bounds, residuals and target uncertainties. changes.csv includes all start/warmup, half, dt and depth pairs; earlier depth comparisons are descriptive. spread.csv retains four-chain sample SD and RMS internal SE. No chain is pooled, and a passing contrast cannot override a failed local or reference gate. Reference uncertainty formulas are numerical consistency diagnostics, not rigorous accuracy or exact-degeneracy certificates.

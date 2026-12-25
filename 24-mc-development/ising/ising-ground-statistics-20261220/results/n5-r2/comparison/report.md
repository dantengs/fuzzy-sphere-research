# N5 single-boundary ground projection

Study: **FAIL**.

All 288 tasks, first/second/full groups and both 128/256 block statistics are retained. Comparisons use 256 blocks. Missing and nonfinite values remain blank in CSV or null in JSON, never zero. Finite-time and global ground targets, trial support and reference uncertainties are separate.

| Point | Passed block-observable rows / total | Failed contrasts | Failed spread | Result | Failed checks |
|---|---|---|---|---|---|
| 0 | 384/384 | 0 | 0 | PASS | none |
| 1 | 376/384 | 0 | 1 | FAIL | spread |
| 2 | 384/384 | 0 | 0 | PASS | none |
| 3 | 384/384 | 0 | 0 | PASS | none |
| 4 | 384/384 | 0 | 0 | PASS | none |
| 5 | 384/384 | 0 | 0 | PASS | none |
| 6 | 384/384 | 0 | 0 | PASS | none |
| 7 | 384/384 | 0 | 0 | PASS | none |
| 8 | 360/384 | 1 | 3 | FAIL | spread, contrasts |

comparison.csv contains E, x, joint phase ratios, uncertainties, bias/deletion diagnostics, autocorrelation/ESS and every gate. references.csv retains global multiplicity, q support bounds, residuals and target uncertainties. changes.csv includes all start/warmup, half, dt and depth pairs; earlier depth comparisons are descriptive. spread.csv retains four-chain sample SD and RMS internal SE. No chain is pooled, and a passing contrast cannot override a failed local or reference gate. Reference uncertainty formulas are numerical consistency diagnostics, not rigorous accuracy or exact-degeneracy certificates.

# N5 PQMC finite-projection screen

Screen: **FAIL**. **Ground-state convergence is not established; N10 is not authorized.**

All chains and first/second/full estimates remain separate. G/T and K/T share the exact four-boundary T=sum(Gaa); this is not a thermal trace or an absolute G,K estimate. Finite-time discrepancies, true sector minima and Ritz offsets are separate columns.

| Point | Passed rows / total | Failed contrasts | Failed chain spreads | Screen | Failed checks |
|---|---|---|---|---|---|
| 0 | 83/288 | 182 | 0 | FAIL | contrasts, local, full_matrix, energy_finite, gap_finite |
| 1 | 68/288 | 121 | 0 | FAIL | local, contrasts, full_matrix, energy_finite, gap_finite |
| 2 | 52/288 | 152 | 2 | FAIL | local, contrasts, full_matrix, gap_finite, energy_finite, chain_spread |
| 3 | 52/288 | 155 | 2 | FAIL | local, contrasts, full_matrix, energy_finite, gap_finite, chain_spread |
| 4 | 80/288 | 167 | 0 | FAIL | local, contrasts, energy_finite, gap_finite, full_matrix |
| 5 | 72/288 | 163 | 0 | FAIL | local, contrasts, gap_finite, energy_finite, full_matrix |
| 6 | 84/288 | 180 | 0 | FAIL | local, contrasts, energy_finite, gap_finite, full_matrix |
| 7 | 64/288 | 181 | 0 | FAIL | local, contrasts, full_matrix, energy_finite, gap_finite |
| 8 | 56/288 | 187 | 0 | FAIL | local, contrasts, energy_finite, full_matrix, gap_finite |

comparison.csv contains every level/gap, joint SE, phase, local diagnostic and ED residual. matrices.csv contains every normalized coordinate and full-chain comparison gate. diagnostics.csv records acceptance, fixed warmup/production lengths, frozen proposal step, autocorrelation inefficiency and effective sample size. changes.csv and spread.csv reuse the reviewed MC table decisions; adjacent beta differences remain descriptive. The half comparison assumes only approximate independence subject to mixing checks, which cannot rule out unseen slower modes. All failures remain in gates.json.

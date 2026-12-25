# DQCP N=5--10 low-energy KK/OPE extrapolation

**Release status: CONDITIONAL.**

This is a deterministic finite-size sensitivity analysis for the four-flavour SO(5) DQCP. It is not a six-flavour O(5) analysis and does not provide statistical confidence intervals.

## Scope separation

- **A: existing N=6--9 generalized spectrum baseline.** The read-only baseline contains 22 hypotheses 10 fitted branches and 11 continuum--bootstrap edges across spin 0--3. Every continuum identity remains ambiguous; it is not recomputed here.
- **B: current N=5--10 low-energy update.** Only phi S T J stress and the projected Tprime branch plus projected phi-phi OPE coefficients are updated through N=10. This is not an N=10 full-spectrum KK census.

## Linear late-window N=7--10 intercepts

| quantity | extrapolated value | RMSE |
|---|---:|---:|
| delta_phi | 0.5883720614343882 | 0.0006513737353672811 |
| delta_s | 2.6818926010883803 | 0.001304658416164404 |
| delta_t | 1.4621009977398258 | 0.001710190882540858 |
| delta_j | 2.0000000000000004 | 1.9229626863835638e-16 |
| delta_stress | 3.0001039216424674 | 4.445163796236762e-6 |
| delta_tprime | 4.2123625012255195 | 0.0015938555163383162 |
| f_s_projected | 0.24108266996878894 | 0.0001973301766868171 |
| f_j_projected | 0.7749137703220721 | 0.00022970305643650311 |
| f_t_projected | 1.236988934544716 | 0.00011815700756206386 |
| f_stress_projected | 0.1769127873617246 | 0.0001936983163243682 |
| f_tprime_projected | 0.09182406966402777 | 0.000133683382485851 |
| f_s_over_f_t_projected | 0.1970424303669146 | 0.00015180727980509249 |

All full-window linear/quadratic fits late-window N=6--10 and N=7--10 fits and linear leave-one-out diagnostics are retained in `fits.csv`. Differences between these fits are model/window sensitivity not statistical error bars.
No confidence interval is reported. Fit spread is only a non-statistical ansatz/window/LOO diagnostic.

The local workspace contains the N=6--8 V/U holdout launch sources but no mirrored scan results. The current remote location `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/vu_lowN_holdout` is unavailable to this local analysis; no sensitivity values are invented from that path.

## Raw/projected and bootstrap interpretation

Leading S J T and stress raw/projected values are paired at every N. For N=9 the local legacy table is raw-only; projected values come from the validated job93 manifest and are not reinterpreted from the local table. The listed scaling dimensions are anchor-energy summaries rather than projected-H expectation values.

Tprime is a projected subspace quantity: N=5--8 and N=10 retain candidate partner and raw subspace hypot diagnostics. That hypot is neither a single-state OPE coefficient nor a sum. The N=9 raw Tprime entry is explicitly pending and is never inferred.

In `raw_vs_projected.csv` the relative difference is `abs(projected-raw)/max(abs(raw),abs(projected),eps())`; it is not `projected/raw-1`.

Only the projected magnitude ratio fS/fT receives a conditional direct comparison with bootstrap `vvs_over_vvt`; a strict same-convention claim is unavailable without the complete 2pt CG and phase mapping. Individual projected phi-phi OPE coefficients and the Tprime raw hypot are never compared with bootstrap `lambda_eff`. Tprime dimension is compared with the pre-declared ordered root only as an ordered spectral correspondence and not as a unique operator identification.

The protected sequences give N=10 DeltaJ=2.0 and DeltaStress=2.999997650338832.

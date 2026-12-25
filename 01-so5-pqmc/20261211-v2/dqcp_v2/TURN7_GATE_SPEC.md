# Turn 7: validation gates and comparison contract

Declared while both deep-projection simulations are still in progress,
before any Turn 7 measurement results or checkpoints are available. The
physical window and subspaces were set when launching those simulations.

* N=4: primary V2 raw connected curve; (V0,V2) and 1x1 held-out GEVP are
  diagnostics. N=5: primary held-out GEVP in (V2,V4) with rank exactly 2;
  (V0,V2,V4), pure V4, exp+c and differenced GEVP are separate diagnostics.
* Two training and validation groups have disjoint fixed chain IDs. Every
  jackknife deletion retrains the selected GEVP. A fixed trained vector's
  held-out signal must be positive with SNR >=2 at each fit time; this is
  necessary but does not prove lowest-state isolation.
* Energy-spectrum comparison to same-g independent ED: for each of E_phi,
  E_J, E_T and E_S, require |PQMC-ED|+2*SE <= 0.15*ED gap, plus a valid
  fixed-window whole-chain jackknife. This is a stringent absolute precision
  budget, not a test chosen to force agreement.
* Use Turn 6's predeclared equal-time budgets 0.15 for E and 0.08 for m2,
  with |difference|+2*SE <= budget for independent dt and Theta comparisons.
  Spectral dt/Theta controls use a 0.15*ED-gap absolute budget per channel.
  A missing matched deep-dt/2 run is UNRESOLVED, not replaced by the
  shallow-dt/2 run.
* Multiple time-dependent raw correlators use the previously specified
  Bonferroni family-wise 0.01 threshold; the correlation among time points is
  retained in chain-level analysis. No finite-dt comparison is treated as a
  zero-discretization proof.
* Require true fixed-weight B3-B2 drift z <2.5, Kish weight ESS >0.85,
  independently checked 50/70-digit numerical diagnostics, all primary
  plateau gates and the existing conservative autocorrelation-length gate.
  A conditional descendant-GLS p >=0.01 is necessary only for derived
  descendant-normalized dimensions, not proof of a spectral plateau.
* A finite-Theta ED pedestal or excited-state obstruction in the exact
  same-geometry reference invalidates the corresponding plateau. Noisy
  data cannot overturn that reference without controlled analysis.
* Controls, missing data, nonfinite errors, unstable jackknife rank, metric
  truncation or failed SNR produce UNRESOLVED. Spot-checks are empirical,
  not rigorous all-path forward-error certificates. No PASS is issued for
  any unexecuted test.
* Before running matched controls, their fixed resource plan is 16 independent
  chains, 120 warmup sweeps and three blocks of 30 measurements, using the
  same physical lags, anchors and fitting window. They are lower-statistics
  controls than the 48-chain main run; failure to meet the above precision
  budgets remains UNRESOLVED.

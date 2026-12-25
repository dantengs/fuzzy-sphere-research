# Turn 8 review: corrected interpretation and gate implementation

The archived Markov chains and their original parameter metadata are unchanged.
`Strang2Sym` remains the historical name for the palindromic channel sequence;
it is not a statement about the global order of the Gaussian-averaged transfer.
For multiple noncommuting modes within one channel, its generic local transfer
error is O(dt^2), hence the fixed-projection-time global error is O(dt).
Old quadratic-order extrapolation values in archived JSON are historical data,
not valid estimates; the current analysis never uses them.

The following implement the existing written contracts. Where an old contract
did not define a numerical threshold, an operational rule is identified below;
it is not represented as a threshold declared before the samples were observed.

* All control fits must have `CONDITIONAL` status, finite estimates, every
  included signal-to-noise ratio at least 2, and full rank when a rank-2
  GEVP is required. Failure is retained with its individual cause.
* `raw_bonferroni` applies a two-sided normal marginal test with family-wise
  alpha=0.01 to the full original family: all 40 anchor pairs and all singlet
  matrix entries, all eight channels at all 40 pairs, and the five equal-time
  observables E, m2, and S_L (L=0,1,2): 485 tests for N=4 and 685 for N=5.
  The whole-chain jackknife supplies errors. Correlations are allowed by
  Bonferroni, but normality and finite-dt versus continuous-time ED remain
  limitations. Missing, zero or nonfinite errors fail closed.
* `ed_pedestal_check` is an operational exact-reference consistency test in
  every declared window and subspace. A non-decaying/invalid fit, wrong rank,
  or finite-Theta ED fitted gap more than 15% away from the exact lowest ED
  gap fails. Every adjacent pointwise effective gap of the selected exact ED
  projected curve in the window must also lie within the same 15% budget.
  Nonpositive, nonfinite or materially complex curves fail closed. For N=5
  the rank-two vector is trained from the exact ED correlator at the declared
  t0 and td; the V0-containing 3x3 basis remains diagnostic only.
  The 15% value reuses the existing spectral ED precision budget;
  it was not separately predeclared as a pedestal threshold. Passing constrains
  the fitted gap in those windows; it does not establish that any constant
  contribution is exactly zero. The full V0-containing GEVP is a diagnostic.
* `window_plateau` requires all declared singlet-window pairs, including each
  N=5 primary early-versus-late pair, plus the previously defined channel
  comparisons. Every primary channel in every declared window must meet the
  status, finite-error and SNR >=2 requirements, including later windows;
  the signal_to_noise gate uses the same readiness checks. The fixed
  common-chain deletion variance and original 0.2 E_J budget are unchanged.
* `control_plateau` applies the same window pairs and channel comparisons to
  each independent half-step and shallow control. Missing or invalid control
  fits and low SNR cause UNRESOLVED, not an implicit pass.

The `dt_diagnostics` output compares archived independent coarse and fine
chains at matched Theta against continuous-time finite-Theta ED. It includes
equal-time observables and every recorded singlet diagonal and primary
one-body channel at each lag. `2*(coarse-fine)` is only a noisy conditional
estimate of the coarse bias if the first-order asymptotic form is already
valid. It is not an exact Gaussian-average transfer calculation, a proof of
first-order scaling at these dt values, or a rigorous systematic error bound.
The requested exact N=4,5 Gaussian-averaged transfer remains unresolved.

# Independent statistical algorithm review

**Static review:** The shared-\(E_0\) covariance is implemented correctly. In particular, the required cross-covariance is
\[
C_{sj}=C_{SJ}-C_{S0}-C_{0J}+C_{00}.
\]
The nonlinear jackknife and covariance-aware delta method serve distinct purposes. The latter is a first-order approximation.

**Issues to address before production**

- `point()` retains the callback’s mutable rank list. A callback that reuses this list can conceal rank changes. Copy the ranks immediately.
- `args=full.copy()` shares arrays with subsequent solves. An in-place callback can contaminate other deletions.
- The Fieller classification conflates an empty confidence set with an unbounded one when \(a=b=0,\ c>0\). The verifier below preserves the current unresolved-report convention.
- Stream labels and IDs alone cannot establish statistical independence, equal block weights, or complete sampling coverage. These require separate provenance checks.
- The no-covariance comparator removes covariance between gaps while retaining covariance within their marginal variances. Its interpretation should be explicit.

The following `check_joint.py` independently reconstructs every sample, validates archived point identities, recomputes stream contributions, and uses a residual-based derivation of the Fieller interval. It rejects discrepancies with `ArithmeticError` and returns the deletion-call count.

The dispatcher implemented a copy of every callback input and returned rank list. The Fieller diagnostics now retain the disconnected, unbounded, half-line, empty and bounded cases, with independently calculated roots in the verifier. Added a separate-sector variance benchmark retaining common E0. The eight original adversarial examples plus a ninth for that benchmark are in synthetic.py. The statistical verifier uses this same estimator callback and independent means and covariance logic. Independent checks of the eigensolver and of the draw provenance remain separate obligations.

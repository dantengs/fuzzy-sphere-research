**Verdict — HOLD before cluster testing.**

### Blockers

1. **Dense reference contractions violate the frozen plan.** Both `total.py:102–169` and `reference.py:102–169` materialize dense annihilation and pair tensors. At N=8, the pair tensor and its first contracted intermediate alone exceed the declared 4 GiB nominal allocation. Implement sparse or bounded-memory spectator contractions in both producers.

2. **Numerical leakage can change the sampling distribution.** `trial.py:267–282` passes projected row masses to `measure.py:136–148`, which normalizes every strictly positive stratum mass. Symmetry-forbidden contributions can acquire roundoff-sized masses through eigendecomposition and QR, then receive a full mixture weight. Enforce analytically forbidden support before normalization and freeze the identical replay rule. Actual grid weighting preserves unbiasedness, but the intended proposal is compromised.

3. **Replay verification is incomplete.** `ischeck.py:10` imports `replay.py`, which was absent during review. The audit cannot currently establish end-to-end compatibility.

### Additional acceptance risk

`evaluate.py:211,228` applies strict floating-point variational and depth inequalities. Deliberately saturated sectors have mathematically equal deterministic roots, so independent rounding can cause rejection. Resolve this prospectively through an explicit equality-certification rule. Do not silently relax the frozen criteria.

### Checks passed by inspection

- Ordered interaction normalization, normal ordering, fermionic signs, orbital raising and exterior-product exchange.
- Projected collective and cosine columns, propagation shift, iteration schedule and positive-diagonal QR.
- Retained widths, dimension counting and cumulative-span definitions agree mathematically across producers.
- Independent interaction noise, shared metric/field draws, integer-grid probabilities and inverse weighting.
- Case names, array types, sector/depth ordering, exact block-symmetry checks, replica ordering and paired jackknife interfaces.
- No hidden ED or truth input identified in the inspected sampling path. The transitive `spectrum.py` dependency was outside the authorized scope.

**Review limits:** Dispatcher branch confirmation used because local Git access was unavailable. Static, blind review only. No numerical execution, filesystem changes or real-data validation.

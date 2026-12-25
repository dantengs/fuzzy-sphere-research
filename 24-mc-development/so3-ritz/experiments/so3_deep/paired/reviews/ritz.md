# Independent review of the paired Ritz solve

**Blind review completed.** I found no prior physical results or numerical hints in the supplied context. I reviewed the four authorized sources, relying on the dispatcher's branch verification because Git access was restricted. No calculations, tests, data access or modifications were performed.

### Review findings

- **Ritz formulation:** The metric truncation, shifted insertion, energy restoration and separate sector solves are mathematically consistent with the design. Raw \(H\) may be nonsymmetric.
- **Covariance:** The paired delete-group jackknife and shared vacuum contribution are correctly formulated. Compare `delta_se` with `separate_sector_se` to assess whether pairing helps. Preserve both outcomes regardless of direction. `no_covariance_se` answers a different question.
- **Diagnostic limitation:** `solve.py:154–164` omits the derivative of the retained metric subspace from its influence approximation. For a moving projector \(P\), the additional term is \(2r^\mathsf{T}(\delta P)c\), where \(r=(H-\lambda G)c\). Consequently, `SEPARATION` is a heuristic. The full jackknife correctly recomputes the subspace.
- **Integrity risks:** `solve.py:59` reconstructs block IDs from row positions. Independently verify the correspondence to actual draw records. Also, `solve.py:186–190` invokes the independent verifier only when `inspect` is supplied. The audit must establish complete callback coverage.
- **Isolation:** The reviewed measurement code separates the full-sum and sampled paths. Native implementation integrity and actual raw-data provenance remain unverified within this scope.

The proposed separate LAPACK callback is preserved in [verify_ritz.py](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/verify_ritz.py). The dispatcher added explicit solve counters for each channel, with coverage on both summation orders. The group/draw correspondence is checked in [check_draw.py](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/paired/check_draw.py). The SEPARATION warning remains a fixed-vector diagnostic. No physical estimates were used in this source review.

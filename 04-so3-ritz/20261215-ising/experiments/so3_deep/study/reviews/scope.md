# Independent scope review for additional moments

**Recommendation: stop with the existing controls** for the requested finite-\(N=12\) candidate scaling dimension. The proposed enrichment is physically justified as an optional test of truncation bias, but unnecessary for that limited claim.

### Physics of the proposed enrichment

The \(D^3\) construction is correct provided the projection commutes with \(D\). For retained projected columns \(\Psi\) and selected Ritz coefficients \(C\), the augmented basis \([\Psi,D\Psi C]\) has matrices
\[
G'=\begin{pmatrix}G&BC\\C^\dagger B&C^\dagger KC\end{pmatrix},
\qquad
B'=\begin{pmatrix}B&KC\\C^\dagger K&C^\dagger M_3C\end{pmatrix}.
\]
Only the selected third-moment block is new. The proposed orbit contraction works if \(A\) contains the **complete** first action through \(h=\mathrm{cap}+2\), and the streamed insertion retains transitions through \(h=\mathrm{cap}+4\). The existing angular quadrature remains applicable because the full first action preserves orbital angular momentum.

### Least costly defensible option

Use the already implemented second-moment variational sensitivity check in `response/observe.py`, alongside depth, cutoff, residual and dual-calibration diagnostics.

If additional enrichment is required, retain the entire original whitened space and append only the two scalar and one per calibration-channel residual directions. A standalone compressed block Lanczos calculation sacrifices nesting without eliminating the third-moment requirement.

### Acceptance and interpretation

- Reject material violations of Hermiticity, Gram positivity, absolute-root monotonicity, independent quadrature agreement or explicit small-shell verification.
- Predeclare residual-rank thresholds and degeneracy handling. Preserve missing roots and nonpositive gaps without substitution.
- Report both calibrated ratios using the same enriched vacuum. Their changes measure sensitivity and carry no variational bound.
- Without \(D^4\), enriched-state full residuals remain unavailable. Neither enrichment nor the existing controls establish primary identity, convergence or a continuum dimension.

**Review scope:** Blind, source-only mathematical review. No numerical execution or outcome inspection. Git access was restricted, so I relied on the dispatcher's branch verification.

Scope decision for the finite-size signal. No third-moment simulation was submitted. The diagnostic in response/observe.py is part of response1. Neither the optional expressions above nor an inferred energy level are additional observations.

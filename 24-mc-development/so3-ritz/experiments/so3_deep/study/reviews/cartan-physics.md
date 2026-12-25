## Independent blind review

**Verdict — the Cartan-pair diagnostic is physically justified as a supplementary readout.** It must preserve every original acceptance decision, failure flag, energy denominator and dimension. An F-even projection is physically appropriate for a future independently frozen propagation of the existing J seed.

### 1. Exact symmetry

Let \(F\) denote the second-quantized flavor exchange specified in the question, with single-particle matrix \(U=I_2\otimes\sigma_x\).

From `so3_ritz/THEORY.md` and `so3_deep/validation/independent.py`, the invariant antisymmetric tensor is

\[
\Omega=e_0\wedge e_3+e_1\wedge e_2.
\]

The exchange interchanges these two terms, so \(U\Omega U^T=\Omega\). It belongs to \(USp(4)\). The flavor-independent density interaction and the singlet pairing interaction are separately invariant. Consequently,

\[
[F,H]=[F,L^2]=[F,C_2]=0,\qquad F^2=I.
\]

It preserves the neutral sector and commutes with the implemented raw particle-hole transformation at half filling.

For the two Cartan matrices,

\[
D_1=\operatorname{diag}(1,1,-1,-1),\qquad
D_2=\operatorname{diag}(1,-1,1,-1),
\]

one obtains

\[
UD_1U^\dagger=D_1,\qquad UD_2U^\dagger=-D_2.
\]

The singlet vacuum is F-even. Hence the orbital dipoles constructed from these matrices produce respectively **F-even and F-odd current states**. This distinguishes the two zero-weight directions of an isolated adjoint multiplet.

### 2. Could the ambiguity arise?

Yes. `neutral.py:237` supplies one J seed, constructed with \(D_1\). Exact single-seed Krylov propagation stays F-even. Moreover, within an exactly degenerate energy eigenspace,

\[
P_E H^k v=E^kP_Ev,
\]

so one seed supplies at most one independent direction.

However, `filtered/filters.py:59–78` enforces \(L^2,C_2,\mathrm{PH}\) only. Both Cartan directions have identical values of those labels. Roundoff in the other F sector can survive these filters and become amplified during orthogonalization and normalization near deflation. Full reorthogonalization alone cannot exclude this mechanism.

A close second root could also represent another multiplet or an unresolved approximation. Energy proximity alone cannot establish its identity.

The frozen comparison in `control_audit.py:322–338` uses the reference cluster sum against one trial weight. A rotation within a numerically recovered degenerate pair can redistribute that trial weight. The supplementary comparison removes this particular basis dependence.

### 3. Discriminating checks for a future experiment

- Implement the determinant sign as
  \[
  (-1)^{\sum_i(n_{i0}n_{i1}+n_{i2}n_{i3})}.
  \]
  An unsigned occupation permutation is incorrect. Verify the signed permutation is orthogonal and involutive.
- Check the commutators independently, including particle-hole symmetry, and verify the singlet and both dipole seed parities.
- For an orthonormal candidate pair \(V\), examine \(V^\dagger FV\) and \(\|(I-VV^\dagger)FV\|\). An isolated complete adjoint pair should have negligible leakage and compressed eigenvalues \(+1,-1\).
- Independently propagate the second Cartan seed in the odd sector. The corresponding spectra and normalized spectral weights should agree under the internal symmetry. Cross-parity overlaps should vanish.
- For the original seed, apply \((I+F)/2\) during expansion before accepting new columns, reorthogonalize and check normalized parity defects. Retain the original full-H residual checks. Use separate even and odd runs when testing completeness.

F-even projection alone cannot establish that the full neutral multiplet was recovered. It would also change the numerical algorithm, requiring a separate frozen experiment.

### 4. Source review

**`cartan.py`**

- Lines 62–84 implement the requested inclusive \(10^{-8}\) trial clustering, reference pre-rotation clustering, accepted-label selection and weight sums correctly. The maximum energy discrepancy compares every included trial root against every accepted reference member.
- Lines 85–95 retain original flags and verification status. The supplementary agreement label can coexist with an original failure and must never override it.
- The diagnostic has no access to F matrix elements. `TWO_AGREE` establishes agreement of total weight under the stated tolerances. It cannot certify opposite F parities, completeness, or current identity.
- Only two trial roots are retained. A third unresolved root cannot be excluded. The supplementary rule also does not establish independent drift convergence for the second root.
- Additional hardening should verify individual residuals, reference weight structure, cut-cluster consistency, receipt schema and count, and per-group assessment sizes. The checker below implements these checks where supported by the publication format.

**`check_edges.py`**

- Lines 39–49 correctly extend label and coverage checks through the maximum energy of the entire selected cluster plus tolerance, including both ordered pre-rotation and rotated spectra.
- Lines 55–71 trust a local receipt without checking its committed blob. They also omit assessment calibration verification and independent reconstruction of cluster identifiers and cutoff membership. A substituted receipt/archive pair could therefore pass this standalone checker.
- Its scope is the optional dipole coverage boundary. It does not independently reconstruct the dipole weight, leakage, dimension or original acceptance decision.

**Review boundary.** I inspected only the authorized definitions and source files. Git access was restricted, so branch and ancestry verification rely on the dispatcher. I performed no scientific execution, writes, archive inspection or measurement verification. No raw-outcome approval is claimed. The following independent checker is supplied unexecuted. It performs exact CSV-byte comparison, including failed rows, and uses Git solely to authenticate the committed publication receipt.

See [independent reconstruction](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/study/verify_cartan.py).

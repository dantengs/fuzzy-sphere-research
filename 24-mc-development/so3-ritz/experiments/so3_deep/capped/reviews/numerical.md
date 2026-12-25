# Independent numerical review before dispatch

**Review status — conditional approval of the mathematical construction. Hold production dispatch pending the integrity and precision safeguards below.**

The review remained blind. Git execution was restricted, so I relied on the dispatcher's verification of the independent worktree and branch. I inspected the authorized source files and mathematical definitions without executing scientific code, reading physical results, or modifying files.

## 1. Independent source review

### Physics and implementation

| Component | Assessment |
|---|---|
| Capped recurrence | The cap operates on the generation of trial columns. The projected moments use unrestricted outer insertions. This is a valid variational construction. |
| Scalar seeds | The omitted final even relative-angular-momentum channel and the contact admixture agree with the stated independent starting space. |
| Current | The two charged branches, their joint pole normalization, and the independent positive-charge construction are consistent. |
| Stress tensor | The quadrupole weight and transfer convention agree with the analytic seed definition. |
| Fermionic signs | The transition parity construction in `orbit.cpp` and the coordinate permutation in `explicit.py` use consistent CAR conventions. |
| Internal projection | The independent Casimir projector, including the charged-sector Cartan terms, provides a genuinely different check of the rotation kernel. |
| Second moment | The complement contribution in `orbit.cpp:458–470` restores transitions above the cap. This is essential for a full-space residual. |
| Physical labels | The explicit validator checks orbital angular momentum, internal Casimir and raw particle-hole parity after projection. |
| References | I found no stored spectral targets, fitted root selections, reference eigenvectors or result-dependent branches in the proposed computational paths. |

The charged-current normalization deserves particular emphasis. With the positive-charge pole normalized using twice its ordinary determinant norm, the neutralized projected column carries the factor \(-2/5\). The corresponding charge-space Gram multiplier is \(8/25\). The independent validator checks both the ladder normalization and the absolute starting column.

The local trace reduction is also justified for these sectors. The diagonal orbital tensor between two fixed-\(\ell\), zero-magnetic-weight states contains only even ranks up to \(2\ell\). Consequently its dependence on the squared magnetic label has degree at most \(\ell\). This argument requires the complete left outer action, which the current implementation retains.

### Pre-dispatch blockers

**1. Bind the native library before loading it.**

`spectrum.py:31–54` loads the supplied shared library before computing its digest. A substituted binary could execute and subsequently report an unrelated digest.

Require an independently authenticated, immutable library snapshot and verify its expected hash before `ct.CDLL`. Bind the execution receipt to that snapshot.

**2. Strengthen raw input validation.**

`spectrum.py:57–69` silently substitutes zero low parts when `tail` is absent. `study()` also permits a mixture of library hashes and quadrature legs.

The campaign verifier should require every low part, canonical high/low decomposition, consistent provenance, exact dimensions, valid deflation sequences and complete sector coverage.

**3. Verify joint moment positivity.**

The production solver checks the metric but does not establish the necessary joint Gram condition

\[
\begin{pmatrix}
G&B\\
B^\mathsf T&K
\end{pmatrix}\succeq0.
\]

It should also check \(K\succeq0\) and \(B+UG\succeq0\). The latter follows from the positive-channel formulation of the specified Hamiltonian. The shifted insertion \(B\) itself need not be positive.

**4. Preserve sufficient precision for cancellation verification.**

`spectrum.py:110–126` computes the signed variance using extended-precision coefficients but saves only binary64 coefficients. The resulting JSON cannot always reproduce the original sign when cancellation is severe.

For strict sign certification, preserve high and low parts of the final coefficients and shifted Rayleigh quotient, together with the signed contraction. Record the NumPy working mantissa independently of the native mantissa.

Until then, the verifier below distinguishes numerical agreement from an independently resolved sign.

**5. Freeze the independent comparison policy.**

The small-shell validator returns binary64 moments and has its own internal consistency tolerances. Freeze a separate cross-implementation comparison rule covering every matrix entry, every pole length, accepted versus rejected columns, and both native quadrature legs.

The current explicit implementation imports helpers from a module that also contains a complete-system eigensolver. Its `calculate()` path does not invoke that eigensolver. For stronger isolation, stage only the required helper definitions or a separately audited minimal helper module.

### Remaining numerical risks

- The rank cutoff changes the retained subspace with depth. A nonnested root warning is meaningful, even though the unfiltered trial spaces are nested.
- A column accepted just above the pole breakdown threshold can amplify angular or internal symmetry contamination. Ordinary pole orthogonality alone cannot detect that.
- The Casimir projector is a polynomial filter. Its commutation, normalization and representation checks are important because intermediate polynomial products can magnify roundoff.
- The equality of the two-depth trial spans is an exact-arithmetic statement. Independent relative metric truncations can still produce different retained spaces.
- A small residual establishes proximity to some spectral value under the usual Hermitian assumptions. It does not establish the desired root's ordinal identity or control the difference of two variational upper bounds.

Only the static review is reproduced above. The independent replay program will be bound separately.

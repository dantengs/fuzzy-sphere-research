# Independent blind physics review

**Verdict:** The route supports conditional finite-size estimates of \(\Delta_S\). The present construction does not establish a continuum scaling dimension. The most important unresolved issues are scalar-state identification, unequal vacuum truncations, and the microscopic identification of the stress tensor.

## 1. Microscopic definitions and state selection

The Hamiltonian conventions are consistent across the implementations. With the unnormalized pair \(P=A_{03}+A_{12}\), the interaction at \(g=1\) is positive semidefinite. The Spin(5) projection, orbital angular momentum assignments, Casimir normalization and physical particle-hole convention are mutually consistent.

Selecting the second ordered root in the even, \(L=0\), internal-singlet sector is appropriate for targeting the first excited scalar, assuming a unique singlet vacuum.

However, three distinct claims require separate verification.

- The second Ritz root is the first excitation within the selected variational space.
- It approximates the actual lowest excitation with those quantum numbers.
- That excitation corresponds to the desired conformal primary \(S\).

Only the first follows directly from the construction. Missing lower states, operator mixing and descendants remain possible.

## 2. Analytical limitations and redundant checks

The two-column construction has a fundamental limitation. Its gap satisfies
\[
s_{\rm pair}\geq 2\sqrt{\operatorname{Var}_A(H)}.
\]
The analytical large-\(N\) behavior derived in [THEORY.md](../../../../../04-so3-ritz/20261215-ising/so3_ritz/THEORY.md#L116) therefore obstructs interpreting this particular gap as a controlled low-energy excitation.

The expanded block construction is a meaningful improvement, with several qualifications.

- The centered contact probe acting on \(A\) is proportional to the centered Hamiltonian acting on \(A\). Adding it again supplies no independent direction.
- Its Ritz-state overlap is already determined by the Ritz energy and vacuum overlap. Consequently, these two spectral weights cannot independently establish scalar identity.
- In `shared1`, the extra directions are orthogonal to both \(A\) and \(HA\). The vacuum seed is therefore already an eigenvector of that projected problem.
- `all2` adds an extra vacuum Krylov direction. Its comparison with `shared2` measures truncation sensitivity.
- Exact Gram positivity, accurate projected diagonalization and interlacing provide algebraic checks. They provide no general bound on the excitation-gap error.

Relevant definitions appear in [so3_deep/THEORY.md](../../../../../04-so3-ritz/20261215-ising/so3_deep/THEORY.md#L19) and [ritz.py](../../../../../04-so3-ritz/20261215-ising/so3_deep/ritz.py#L115).

## 3. Protected-current and stress normalizations

The conditional cylinder conversions
\[
\widehat\Delta_S^{J}=\frac{2s}{j},\qquad
\widehat\Delta_S^{T}=\frac{3s}{t}
\]
are correct assuming a common relativistic conformal limit, velocity, vacuum and correctly identified protected states.

The current dipole has suitable quantum numbers. Conservation of its integrated charge alone does not establish the identity of its lowest excited state.

**I found a substantive discrepancy in the stress verification.** The control plan describes a full energy-density quadrupole. Both [neutral.py](../../../../../04-so3-ritz/20261215-ising/so3_deep/validation/neutral.py#L205) and [independent.py](../../../../../04-so3-ritz/20261215-ising/so3_deep/validation/independent.py#L167) instead construct the particle-hole-even **pairing** quadrupole.

On the original projected filled shell, the density contribution vanishes under quadrupole weighting, making the seed equivalent up to sign. The improved vacuum has no established corresponding identity.

Reconstruct the full quadrupole from every Hamiltonian channel and compare its action and spectral weights with the pairing probe on the improved vacuum. The two existing implementations share this physical assumption, so agreement between them cannot resolve it.

## 4. Two reference vacua

[calibrate.py](../../../../../04-so3-ritz/20261215-ising/so3_deep/calibrate.py#L56) uses the expanded scalar vacuum in the numerator and the original two-column vacuum in the primary calibration denominators.

This is defensible as a predefined truncation diagnostic. It lacks a controlled cancellation of variational errors.

I recommend reporting both conventions explicitly, prioritizing a common, independently converged vacuum for physical interpretation. The alternative vacuum subtraction should remain a systematic-sensitivity check.

Also,
\[
\frac{2t}{3j}=\frac{\widehat\Delta_S^J}{\widehat\Delta_S^T}.
\]
This is a valuable relative-scale test, but algebraically redundant as a third dimension determination.

## 5. Independent small-system control and dipole

The explicit neutral-sector control is well motivated. Independent Hamiltonian constructions, symmetry resolution, full residuals, cluster multiplicities and repeated spectral coverage provide meaningful finite-system validation.

Limitations remain.

- The reference calculation is ED-based, despite its isolation from the trial solver.
- Two iterative eigensolves cannot rigorously exclude a jointly missed eigenstate.
- The audit independently reconstructs dipole norms and weights, but the final candidate selection and descendant conversion rely on [assess.py](../../../../../04-so3-ritz/20261215-ising/so3_deep/validation/assess.py#L98). Independently reconstruct those decisions as well.

The proposed dipole ratio
\[
\frac{E_S-E_0}{E_1-E_S}
\]
is physically motivated if the selected state is the first conformal descendant. Weight concentration and small vacuum leakage are useful diagnostics. Their prescribed thresholds do not establish the conformal algebra.

A stronger test would separate raising and lowering components using the Hamiltonian commutator, test suppression of the lowering action on \(S\), inspect lower-energy spectral leakage, and verify additional descendant quantum numbers and spacings.

## 6. Recommended route for \(N=12\) without ED input

| Priority | Method | Required verification |
|---|---|---|
| 1 | Symmetry-resolved orbital MPS/DMRG with the contact interaction represented as an MPO | Multiple targeted states, bond-dimension convergence, full energy variances, independent initializations |
| 2 | Projector auxiliary-field Monte Carlo with connected multi-operator correlation matrices | Projection-time, time-step and operator-basis convergence, independent replicas, vacuum subtraction |
| 3 | Deeper projected block Krylov calculations | Additional Hamiltonian moments, full residuals, enlarged independent scalar probes and matched current/stress depths |

These are prospective methods. Their practical resource requirements at \(N=12\) remain unverified here.

For a definitive scaling-dimension claim, establish criticality independently, verify current and stress Ward identities, confirm scalar-primary identification through conformal towers, and demonstrate controlled convergence across multiple sizes.

**Recommended reporting language:** “Conditional finite-size estimates of the first even-singlet scaling dimension, subject to variational convergence, protected-state identification and the conformal-limit hypothesis.”

---

**Review boundary:** I examined authorized definitions, analytical derivations and implementation source only. Git branch inspection was restricted, so I relied on the dispatcher's branch verification. No scientific code was executed, no files were changed, and no physical results or raw outcome evidence were inspected. This is a source-level physics review, without numerical certification.

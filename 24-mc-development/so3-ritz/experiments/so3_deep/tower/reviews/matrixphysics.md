# Independent check of finite-size contact normalization

**Blind review verdict — the proposed mathematics is sound, subject to three clarifications before execution.** No change to the Hamiltonian, trial space, or selected roots is needed.

### Mathematical checks

- **Hamiltonian.** With \(g=V_0=1\),
  \[
  H=2\sum_{a<b,t}A^\dagger_{ab,t}A_{ab,t}-\mathcal V,\qquad
  \mathcal V=\sum_t(A_{03,t}+A_{12,t})^\dagger(A_{03,t}+A_{12,t}).
  \]
  The five positive channels in `neutral.py` are algebraically equivalent to the density-minus-pair implementation in `independent.py`. There is no missing factor of two. Also, \(-\partial_g H=\mathcal V\) at fixed density coupling.

- **Connected amplitude.** For normalized trial states, let \(v=(1-|0\rangle\langle0|)\mathcal V|0\rangle\). Then
  \[
  m_N=|\langle S|v\rangle|=\|v\|\sqrt{w_1}.
  \]
  The correct zero-based indices are `S[:,0]`, `S[:,1]`, and `connected["S"]["weights"][1]`. This agrees with `filtered/ladder.py:177–199`. Squared weight alone cannot determine the amplitude.

- **Local normalization.** Writing \(A_N=4\pi R_N^2\), the product of two normalized LLL orbitals contributes the contact CG coefficient times \(N/\sqrt{A_N(2N-1)}\). Consequently,
  \[
  f_N=\frac{N^2m_N}{A_N^2(2N-1)},\qquad
  d_N=-\frac{2\log(f_N/f_{N-1})}{\log[(N-1)/(N-2)]}.
  \]
  Both formulas in `tower/plan.md:40–50` are correct for \(R_N^2=(N-1)/2\). The two alternative conventions are legitimate sensitivity checks. No additional multiplicity factor is required.

- **Energy dipole.** The target labels \((L^2,C_2,\mathrm{PH}_{raw})=(2,0,-1)\), the two energy units, the moment identity and the commutator error bound are correct. The existing truncated-spectrum lower bound in `control/tower.py` also follows from the stated residual and orthogonality bounds. None establishes primary identity independently.

### Clarifications before execution

1. **Specify dipole normalization.** The literal LLL-projected \(\cos\theta\) moment of a spin-\(N-1\) contact pair has weight \(M/N\), up to axis orientation. The registered \(M/(N-1)\) convention differs by an overall factor \(N/(N-1)\). Retain it for consistency and label raw norms accordingly. Normalized moments, leakage ratios and \(\eta\) are unchanged.

2. **Freeze amplitude sensitivity explicitly.** Apply the relative-agreement and threshold-crossing checks directly to \(m_N\) from both implementations. Agreement of the connected vector norm alone does not protect a small projected amplitude. Define equality at the cutoff as missing and preserve both underlying measurements.

3. **Separate verification from selection.** Compute and seal the trial-only observables before attaching the existing low-mode acceptance flag. That flag incorporates reference-spectrum and overlap checks (`control_audit.py:319–367`). Describe accepted slopes as reference-conditioned diagnostics. Keep all sizes and missing flags visible.

No new diagonalization, descendant search, fitted extrapolation, or additional simulation is necessary for this diagnostic.

**Review scope.** I reviewed the authorized definitions and source implementations only. Git access was restricted, so I relied on the dispatcher’s branch verification. No scientific code was executed, no files were changed, and no physical outcomes or sealed payloads were inspected. Actual raw-output verification remains outstanding for the new diagnostic.

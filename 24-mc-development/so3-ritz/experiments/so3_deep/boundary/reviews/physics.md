# Independent physical design review of the excitation boundary

## Independent blind review

**Recommendation — run A at \(N=8\), then a nested boundary-expansion test at \(N=9,\ldots,12\).** The latter can separate interior-depth sensitivity from omitted excitation sectors without constructing the entire enlarged recurrence.

### 1. Decisive fixed-size comparison

Independently implement the full neutral and positive-charge determinant spaces using pair-annihilation incidence maps, explicit symmetry generators and matrix-free Hamiltonian application. No Hamiltonian eigensystem is needed.

Freeze three cap configurations \((h_S,h_J,h_T)=(4,3,4),(6,5,6),\mathrm{full}\), each at identical depths through eight. Extend the unrestricted calculation to predeclared greater depths, for example 12 and 16.

Compare:

- Every recurrence norm, deflation mask and off-diagonal \(G,B,K\) element against the production implementation at matching caps.
- Absolute vacuum, excited scalar, J and T energies, followed by common-vacuum gaps, both calibrations, residuals and overlaps.
- Identical whitening rules, plus a nested-space comparison retaining previously accepted directions.

A matching-cap discrepancy indicates an implementation or convention problem. Differences across caps at fixed depth diagnose cap sensitivity. Further unrestricted-depth changes diagnose ordinary Krylov truncation. Separate these effects before interpreting size dependence.

The existing `explicit.py` restricts validation to \(N\le6\). Its explicit sparse Hamiltonian and Casimir products require a memory-conscious redesign for \(N=8\).

### 2. Recommended scalable experiment

Write \(\Phi\) for capped pole columns, \(Q\) for the appropriate internal projection/intertwiner, and \(\Psi=Q\Phi\).

First retain the complete original whitened space and append the next capped recurrence directions. Let \(Y\) be an orthonormal basis of this enlarged space. For selected coefficients \(c\), append

\[
r=(I-YY^\dagger)D\Psi c
  =(I-YY^\dagger)Q(1-P)D\Phi c,
\]

provided the projected interior image \(QPD\Phi c\) is retained in \(Y\).

**This directly isolates the omitted boundary contribution.** Only raising transitions from the maximal retained excitation shell contribute. Compare the original space, capped extension, and boundary extension separately.

Predeclare two scalar directions and one each for J and T. A solver-independent choice uses the first affected analytic descendants \(D^2F\), \(Dw_2\), \(DJ_F\), \(DT_F\) as input poles. A stronger adaptive diagnostic uses the four internally obtained Ritz vectors under a frozen selection rule, with independently sealed first-stage matrices and no external spectral input.

The enlarged Gram and cross-Hamiltonian blocks follow from \(G,B,K\). The new-new Hamiltonian block requires the selected cubic moments

\[
c_i^\dagger\Psi^\dagger D^3\Psi c_j.
\]

Apply unrestricted \(D\) to both selected poles and use angular quadrature for the single central insertion. Retain every complementary transition, potentially reaching \(h=8,7,8\). Quadrature on both outer actions is unjustified. Updated full residuals require fourth moments.

Nested absolute Ritz energies cannot increase. Gaps and calibrated ratios have no corresponding monotonicity guarantee.

### 3. Essential safeguards

- \(D\) changes \(h\) by \(0,\pm2\). The original caps preserve depth two, enlarged caps preserve depth three. The F branch has one additional exact layer. Maximum physical \(h\) is \(2N\) for S/T and \(2N-1\) for J.
- Raw PH maps \(h\to2N-h\). Verify compensated PH during recurrence and raw \((+,-,+)\) after projection. Keep physical parity conventions separate.
- Include charged Cartans and all intermediate charges in \(C_2\). Verify J lowering, the \(-2/5\) amplitude and \(8/25\) charged Gram conversion independently.
- Scalar seed count increases with N. Repeat using the common \(F,r=2,4\) seed subset across \(N=8\ldots12\) to isolate this additional size-dependent convention.

**Low-rank factorization** is valid if lossless and symmetry-preserving. Approximate rank truncation introduces another uncontrolled bias. I would prioritize the boundary expansion and a separate J-cap-five trial. Neither alone certifies convergence.

**Review status.** Blind source and mathematical review completed. Git access was restricted, so I relied on dispatcher verification. No scientific execution, writes, physical outcomes or raw numerical evidence were accessed. Runtime feasibility and numerical correctness remain unverified.

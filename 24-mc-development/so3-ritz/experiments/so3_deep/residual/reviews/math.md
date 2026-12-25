# Independent physical review of the full-space diagnostic

## Blind mathematical review

**Verdict — the full-space variance identity is correct.** I found one concrete acceptance-rule defect and several points that should be made explicit before certification. The rotational conventions and the single fixed contact insertion are consistent with the underlying Hamiltonian.

### 1. Positive-semidefinite checks need correction

residual/plan.md, line 32 (`plan.md#L32`) appears to require positive semidefiniteness of all three matrices.

This is incorrect for \(B\). From \(DA=-x_0\) and the projected seed overlap,

\[
 B_{AA}=-\frac{2U}{N+1}G_{AA}<0.
\]

The correct requirements are

\[
 G\succeq0,\qquad K\succeq0,\qquad B=B^\dagger,
 \qquad
 \begin{pmatrix}G&B\\B^\dagger&K\end{pmatrix}\succeq0.
\]

The last condition follows because this is the Gram matrix of the combined projected columns and their \(D\) images. Also require \(\ker G\subseteq\ker K\). The original columns are redundant, so strict positive definiteness of the raw Gram matrix is inappropriate.

### 2. Internal rotational average and signs — pass

The stated rotation in orbital-local order \(0231\) preserves the symplectic pairing \(03+12\). Its relative minus signs are consistent with the Hamiltonian in reference/dqcp_v2/ed.py (`ed.py#L54`).

The measure \(6y(1-y)\,dy\) follows from the normalized polar measure on \(\mathrm{Spin}(5)/\mathrm{Spin}(4)\simeq S^4\). The stated factorial expression correctly integrates the determinant products.

Three implementation-sensitive points deserve explicit checks.

- Changing determinant order from \(0123\) to \(0231\) contributes the local fermionic phase \((-1)^{n_1(n_2+n_3)}\). Apply the permutation consistently to states and operators.
- Neutrality and matching doublet occupations guarantee an even total number of off-diagonal transitions. The sign still depends on their directions and doublet membership.
- The reduced angular integral represents the complete stabilizer-invariant matrix element. An individual determinant need not be a singlet. Averaging the one-body rotation before taking its determinant would be incorrect.

These conventions agree with the alternative signed-word representation in projected.py (`projected.py#L131`).

### 3. Completeness of the \(D^2\) identity — pass

Let \(P_0\) project onto spatial angular momentum zero. Schur’s lemma gives

\[
 P_0d_aP_0=\frac1U P_0DP_0.
\]

Since \(Q\) commutes with spatial rotations and \(Du_i\) remains a spatial scalar,

\[
 K_{ij}
 =U\langle Du_i|Qd_a|u_j\rangle
 =U\sum_t\langle d_tu_i|Qd_a|u_j\rangle .
\]

This retains every intermediate contribution, including coincident insertions and fermionic contractions. No commutativity assumption between distinct contact terms is needed.

Fixing both insertions would retain unwanted nonscalar intermediate components. The plan correctly forbids that substitution.

**Important completeness condition:** the explicit small-system comparison must construct the Gram matrix of \(QDu_i\), or equivalently insert \(Q\) once between the full images. A bare unprojected \(Du_i\) Gram matrix would test a different quantity.

### 4. Redundant calculations and independent checks

For every original seed \(p\) whose image \(Dp\) is stored,

\[
 B_{:p}=G_{:Dp},\qquad K_{:p}=B_{:Dp}.
\]

Thus only the image–image block of \(K\) contains genuinely new fourth-moment information. The remaining entries are valuable independent consistency checks.

A particularly useful safeguard against accidentally computing a projected residual is

\[
 K-B^\dagger G^+B\succeq0.
\]

This measures leakage outside the complete stored column space. Replacing \(K\) with \(B^\dagger G^+B\) would erase that information and could produce misleadingly small residuals.

The two fixed-contact choices and reversed traversal share the same mathematical identity. They provide useful implementation checks, while the independent explicit construction supplies stronger verification.

### 5. Interpretation for finite-size \(\Delta_S\)

The residual formula is correct for the normalized physical state \(\psi\). When \(E\) is its Rayleigh quotient, it is exactly the energy variance,

\[
 r^2=\langle H^2\rangle_\psi-\langle H\rangle_\psi^2.
\]

For a Hermitian Hamiltonian,

\[
 \operatorname{dist}(E,\operatorname{spec}H)\le r.
\]

This establishes proximity to some eigenvalue in the relevant symmetry sector. Identifying the vacuum and first excited scalar requires additional spectral coverage or separation evidence.

Conditional on correct identification of both levels, the scalar-gap error is bounded by \(r_0+r_S\). The primary estimate

\[
 \widehat{\Delta}_S=\frac{2s}{j_2}
\]

also depends on the independently truncated current and vacuum energies in \(j_2\), as defined in calibrate.py (`calibrate.py#L56`). The scalar residuals alone cannot certify that denominator, the conformal identification, or finite-size corrections.

The proposed \(r_0/s\) and \(r_S/s\) are appropriate convergence diagnostics. They should remain separate from statistical uncertainties.

### 6. Numerical certification caveat

The residual cancellation budget should include propagated errors from **all three matrices**, coefficient normalization and energy rounding. Agreement between two evaluations of \(K\) cannot establish a rigorous bound on shared systematic errors. Preserve signed residual squares and distinguish unresolved roundoff from a certified zero.

**Review scope:** Blind, read-only theoretical inspection completed. I relied on the dispatcher’s branch verification because Git access was restricted. No scientific code was executed, no files were changed, and no physical data or outcomes were inspected. The residual implementation and actual raw-output verification remain unassessed under this mathematical-preflight scope.

The acceptance statement was clarified before any run. Only G, K and the joint Gram matrix require semidefiniteness. B is Hermitian. Preserve unresolved signed squares, and include input rounding terms in the numerical sensitivity estimate.

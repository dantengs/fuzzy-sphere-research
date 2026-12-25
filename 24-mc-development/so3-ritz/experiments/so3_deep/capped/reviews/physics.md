# Independent physical review of the pole restriction

**Verdict — the capped construction is valid as a variational family**, provided the cap acts only during pole-state generation. Both existing rotation kernels survive. The principal limitation is that the resulting projected columns cease to be exact Hamiltonian Krylov descendants once truncation becomes active.

### 1. Projection kernels and PH

Let \(K=\mathrm{Spin}(4)\) stabilize \(F\). The occupation cap commutes with \(K\), spatial rotations and both Cartan charges. Consequently \(B=P_{\rm cap}DP_{\rm cap}\) preserves the required stabilizer representations.

- **S and T** remain stabilizer singlets.
- **J** retains the four-dimensional tangent representation. Its two charged components must undergo identical recurrences and truncation rules.

For matching doublet occupation blocks, with \(2m\) singly occupied slots and \(2d\) differing slots, retain

\[
K_0=\epsilon\,6\,\mathrm B(m-d+2,d+2),
\qquad
K_J=K_0\frac{s_Ls_R+3(m-2d)/(m+4)}{10}.
\]

Here \(s=N_0+N_1-N\), and \(\epsilon\) is the existing fermionic rotation sign. The derivation requires stabilizer covariance, not merely charge conservation. These formulas agree with `scalar_norm.cpp:184–214` and `scale_norm.cpp:14–44`.

**PH survives through a compensated symmetry.** Raw PH sends \(h\mapsto2N-h\), so it does not commute with the cap. Let \(w=(01)(23)\) exchange the two flavor pairs. Then \(w^{-1}\mathrm{PH}\) fixes \(F\), preserves \(h\), and commutes with \(B\). The symmetric transfer kernels are even and the specified current is odd under this compensated transformation. Full orbit projection therefore restores raw PH labels \((+,-,+)\) for S, J, T. Check these explicitly after projection, keeping physical parity conventions separate.

### 2. Independent small-\(N\) J validator

I recommend a charged-sector Casimir projector without Hamiltonian diagonalization.

Define

\[
R_+=E_{02}+E_{13},\quad R_-=R_+^\dagger,\quad
Z=[R_+,R_-]=\operatorname{diag}(1,1,-1,-1).
\]

Generate \(v_k=B^kJ_{R_+}F\) in the single positive-charge sector. Independently construct the complete many-body Casimir with all intermediate charges, and obtain the orthogonal projector \(\Pi_{10}\) onto \(\ker(C_2-3I)\). Never cap this projector.

The neutral current column and its matrix elements must satisfy

\[
\psi_k=-\frac25\widehat R_-\Pi_{10}v_k,
\qquad
\langle\psi_i|O|\psi_j\rangle
=\frac8{25}\langle\Pi_{10}v_i|O|\Pi_{10}v_j\rangle ,
\]

for \(O=I,D,D^2\). The hat denotes the unweighted global generator.

The amplitude factor \(2/5=4/10\) follows from projecting the four tangent directions into the ten-dimensional adjoint. The additional factor two in the Gram normalization comes from using one charged component. With both components combined, the prefactor is \(4/25\).

Independently check \(\psi_0=J_ZQF\), including absolute normalization, and compare every off-diagonal matrix element.

### 3. Recommended depth and safeguards

- **Prefer \(h\le5\) for exact third-depth J** if affordable. Each D changes rank by at most two. The proposed \(h\le3\) already truncates \(D^2J_F\). Likewise \(h\le4\) preserves \(D^2F\), but generally truncates \(D^2X_rF\) and \(D^2T_F\).
- Retain unrestricted outer insertions, including rank \(h_{\rm cap}+2\). Check complete orbital sums against the scalar, J and T quadratures separately.
- Verify \(DF=-X_0F\), projected seed closure, Gram positivity, Hermiticity, angular momentum, Casimir, PH and full-space residuals. Do not enforce descendant or Hankel identities beyond exact depth. Projected seed redundancies need not survive further capped actions.
- Fixed cap gives polynomial determinant support bounded by \(\sum_{h\le c}\binom{2N}{h}^2\). Increasing recurrence depth cannot guarantee convergence to the true low-energy sector. Chebyshev columns improve conditioning but span the same polynomial space at equal degree.

The existing C++ fixed widths and size limits also require revision before claiming general-\(N\) support.

**Review status:** Blind, read-only mathematical and source review completed. Git access was restricted, so I relied on the dispatcher’s branch verification. No scientific code executed, files changed, or physical outcomes accessed. The proposed validator and normalization identities remain numerically untested.

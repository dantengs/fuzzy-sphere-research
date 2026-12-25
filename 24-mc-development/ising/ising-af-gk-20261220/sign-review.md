# Prospective Ising G/K review

CLEAN. Independent algebraic and source review only. No execution of scientific code, empirical validation or access to comparison data. Inputs are the requested AGENTS and skill guidance, `experiments/so3_deep/ising2/trial.py` and `experiments/so3_mc/fields.py` at c07d8cabd6a35b7a2ba690488727dd95cbb08ba2 and the separately supplied `fuzzy_ising_3d_v2/model.py` (external to this pin). No dependencies read.

**Decision.** The direct charge and longitudinal-spin Gaussian decomposition below admits complex weights throughout the size range guarded by trial.run for the trial couplings. This is an analytic obstruction to declaring that representation sign-free. It does not rule out other decompositions. Neither an absolute-square guide nor the extra layer in model.py establishes positivity for the target. A positive proposal with explicit phase estimation remains mathematically possible. Its practical precision is unknown.

## Target and conversion

Take \(N=2s+1,\ m_i=i-s\), mode order \(2i=\uparrow,2i+1=\downarrow\), particle count \(N\), \(M=0\). From trial.basis, action and operators,
\[
 H=-h\,d\Gamma(X)+\sum_{a+b=i+j}V_{ab,ij}
 c^\dagger_{a\uparrow}c^\dagger_{b\downarrow}c_{j\downarrow}c_{i\uparrow},
 \qquad (h,V_0,V_1)=(3.16,9.5,2).
\]
Here \(X,Y,Z\) are Pauli matrices, \(d\Gamma(A)=c^\dagger A c\). Each fixed-sum block is \(V_0 P_y+V_1 P_w\), normalized outer products with \(y_{ij}=\sqrt{\binom{2s}i\binom{2s}j}\), \(w_{ij}=(i-j)y_{ij}\), omitting a zero vector. These are the maximal and next pair angular momenta, by lowering the highest product and its antisymmetric one-step excitation. Opposite spins are ordered once. There is no extra pair half. Exchange is \(\Gamma(X)\) including the sign of each double occupation. Trial sectors use \(L^2=L_-L_+\) on \(M=0\) and exchange parity. Its layers count doubles. Its shifted polynomial iteration is neither a physical energy shift for K nor a finite-time exponential.

Use the Hermitian \(A_{\ell m}\) of model.py after permuting its spin-major order. With \(D=d\Gamma(I\otimes A), S=d\Gamma(Z\otimes A)\) in spin-major notation, adopt explicitly
\[
 H_{\rm int}=\sum_{\ell m} U_\ell(D_{\ell m}^2-S_{\ell m}^2).
\]
The file defines matrices and couplings, not a complete propagation prescription. This convention gives exactly \(4\sum U_\ell A_{ai}A_{bj}\) as pair kernel because opposite-spin densities commute and all same-spin terms cancel, including contractions. The Hermitian combinations preserve the contracted tensor sum since \(N_{\ell m}^\dagger=(-1)^m N_{\ell,-m}\).

Normalization matters. Write \(d=N-1\), \(U_\ell=g_0/N-\ell(\ell+1)g_1/N^2\). The 3j matrices are projected unit-sphere harmonics (integrate normalized degree-d spinor monomials against harmonics, or use tensor covariance and the top diagonal element). Thus the pair form integrates the coincident wavefunction product and its Laplacian contact correction. Equivalently the kernel before LLL projection is \(4(g_0/N+g_1\Delta_1/N^2)\delta(\Omega_1,\Omega_2)\). Relative order \(r\) contributes a zero of order \(2r\) to the diagonal pair probability, so only \(r=0,1\) survive. For the highest product the single density is \(p=N x^d/(4\pi)\), \(x=(1+\cos\theta)/2\). Integrating gives \(\int p^2=N^2/[4\pi(2d+1)]\) and \(\int|\nabla p|^2=(d/2)\int p^2\). Hence
\[
 V_0=(Ng_0-dg_1/2)/[\pi(2d+1)],\qquad
 (2d+1)V_0+(2d-1)V_1=Ng_0/\pi
\]
by tracing the ordered orbital pair kernel (only the monopole has trace). Therefore use \(v_r=\pi V_r\) in couplings_from_pseudopotentials under this convention, or multiply its U from inputs \(V_r\) by \(\pi\). Recheck any additional prefactor upstream. The defaults are different. The source's \(+hX\) maps to \(-hX\) by down-spin rephasing, which also changes exchange by \((-1)^{\hat N}\) and swaps polarized boundaries.

The charge monopole costs \(U_0\hat N^2/(4\pi)\). Restore it in K if factored out at fixed number. Keep the spin monopole. For a full trace use \(\hat N^2=(\hat N-N)^2+2N\hat N-N^2\), retaining the linear term or explicitly compensating with a chemical potential. The centered proof below concerns that compensated trace. Canonical extraction can restore the scalar exactly.

## What the field integrals prove

For a term \(q O^2\), averaging \(\exp(\sqrt{-2\delta q}\,x O)\) over a standard real Gaussian gives exactly \(\exp(-\delta q O^2)\). For positive U this means imaginary charge and real spin, reversed for negative U. Centering subtracts the trace half of a one-body generator in Fock space. Noncommuting terms require an ordered limit. A symmetric product of exact terms has local error \(O(\delta^3)\), global \(O(\beta\delta^2)\) at fixed beta. A single exponential of a Gaussian sum needs a separate order derivation. Finite quadrature needs its own error and support analysis.

**Sufficient condition.** Suppose all active U are nonnegative. Let B be the ordered single-layer product, \(p=\exp(\sum_j {\rm tr} F_j/2)\) for generators \(F_j\), so \(p^2=\det B\). Maintain this continuous phase, never a principal square root. For generators \(iI A,Z A,hX\) with real coefficients and Hermitian orbital A,
\[
 B^\dagger Y B=Y,\qquad B^\dagger X B-X\succeq0
\]
for forward \(h\ge0\) in the target sign convention. Indeed the first two generators preserve both forms and \(hX\) contributes \(2hI\) to the second derivative in the sense \(F^\dagger X+XF\). Congruences telescope. The inequality is strict with nonzero forward field time.

* The centered Fock trace \(\det(I+B)/p\) is real by \(B^{-1}=YB^\dagger Y\) and \(|p|=1\). Strict growth precludes a unit-modulus eigenvalue. Continuity from zero auxiliary amplitudes fixes positive sign, with zero field obtained by a limit. Adding a scalar imaginary number twist preserves the argument. Averaging the centered twisted trace therefore gives nonnegative half-filled canonical weight. Other particle numbers carry Fourier phases.
* For a Slater boundary Q spanning all positive X modes the weight is \(\det(Q^\dagger BQ)/p\). In X blocks, Jacobi's complementary minor identity gives \(\det B_{++}=\det B\,\overline{\det B_{++}}\) since Y swaps blocks. Growth gives \(B_{++}^\dagger B_{++}\succeq I\). Continuity again fixes sign. Reverse X for the opposite field convention. This proof covers neither arbitrary trial columns nor general matrix elements.

**Failure and counterexample.** For positive input pseudopotentials the minimum is
\[
 N^2 U_{N-1}=(2N-1)[v_0-(2N-3)v_1].
\]
This is negative for the trial ratio at every \(4\le N\le8\). The distinct model defaults obey the same test with their own ratio. \(U_0,U_1>0\) here. Losing the invariant alone would only remove a proof. The following allowed pulses actually produce a phase.

Use the real spin monopole and dipole and the imaginary spin highest diagonal multipole. Absorb nonzero normalizations into field amplitudes. Set
\[
 z_i=b+c m_i+i t a_i,\quad a_i=(A_{N-1,0})_{ii},\qquad
 B=e^{rX}\exp[Z\otimes{\rm diag}(z_i)]e^{s'X},\quad r+s'=\beta h .
\]
All other fields vanish. The diagonal multipoles commute and can be placed together in one field step, or compressed into a pulse in the ordered limit. No charge phase occurs. The polarized overlap is \(e^{N(r+s')}\prod_i\cosh z_i\). The trace polynomial is
\[
 \det(I+uB)=\prod_i(1+2u C\cosh z_i+u^2),\qquad C=\cosh(\beta h).
\]
For real c choose \(S_k=\sum_i a_i e^{-kc m_i}\ne0\) for \(k=1,2\), possible by distinct exponents and nonzero a. Since \(\sum a_i=0\), the log derivatives in t at zero for the overlap and full trace at \(u=1\) have respective leading terms \(-2i e^{-2b}S_2\) and \(-i e^{-b}S_1/C\) as b increases. For the canonical coefficient of \(u^N\) the leading derivative of its logarithm is
\[
 -2i e^{-2b}\left[S_2+C^{-2}\sum_{i\ne j} a_i e^{-c(m_i+m_j)}\right].
\]
Indeed at this order one flips a single spin or creates one empty and one double orbital. The bracket equals \((1-C^{-2})S_2+C^{-2}S_1\sum_j e^{-cm_j}\), nonzero for sufficiently large positive c by the nonzero lowest endpoint of the highest tensor (the extremal 3j coefficient). Restricting also to \(M=0\) removes the empty-double term. Thus these weights become complex for finite amplitudes on open neighborhoods. The argument applies to continuous fields and splits realizing or approaching these pulses. It does not certify a particular discrete field table. Conjugate path averaging can restore reality without proving positivity.

**Layers and projections.** model.py specifies identical layer couplings. With common fields and total densities, squaring the layer sum adds interlayer interactions and doubles the half-filled particle count. This changes the finite-size Hamiltonian. Identical factors give \(w^2\), positive for real w, generally complex for the pulse above. For a full trace this factorization precedes total-number projection. For a product Slater boundary it requires factorized boundaries. A genuinely conjugate second factor including scalars and boundaries gives \(|w|^2\). A particle-hole rewrite must reproduce the same trace including constants and transformed boundaries. It cannot turn the complex example into a modulus square. A Kramers proof would require a fixed commuting antiunitary squaring to minus identity for each field product and compatible boundaries and scalars. Spin mixing defeats a simple up/down factorization. No such proof follows from identical layer labels.

For target projection use the particle and M projectors, the L projector (e.g. Haar integration with \((2L+1)\chi_L^*\) using normalized Haar measure on SU(2)), and \((1+p_X\Gamma(X))/2\). Individual histories need not commute with these operators. Insert group actions inside determinants, retaining their coefficients. Even with a positive unprojected ensemble the character and parity sums can have cancellations. For example the odd projector subtracts the exchange term even at identity propagation. This alone does not prove a negative total projected weight. Sampling projected weights requires a separate proof or phase handling. Sampling with a positive guide moves all remaining signs and phases into observables.

fields.group illustrates a guide, incremental normalizers and endpoint measurement before resampling. Its specific block determinant, metric, orientation response, determinant divisor and channel normalizations have no established Ising interpretation here. Reuse the bookkeeping only with support and unbiasedness checked. A guide must cover every nonzero numerator including at overlap zeros.

## Direct insertion and comparison contract

Freeze the meaning of finite time. For trial states \(v_j\), sector projector P and \(\psi_j=P e^{-\beta H/2}v_j\), measure
\[
 G_{ij}=\langle\psi_i|\psi_j\rangle,\quad K_{ij}=\langle\psi_i|H|\psi_j\rangle .
\]
Use independently integrated left and right halves. Mirroring one sampled half changes the integral. With projection on both sides of H this also defines the finite-step target when a split breaks symmetry. Collapse projectors only where commutation is justified. A thermal alternative with operator columns is \(\psi_j=P e^{-\tau H/2}O_j e^{-(\beta-\tau)H/2}\) in Hilbert-Schmidt space, using \({\rm Tr}(\psi_i^\dagger\psi_j)\) and \({\rm Tr}(\psi_i^\dagger H\psi_j)\). Left H measures absolute energy. A commutator measures a different quantity. Fix the trace domain and normalization in advance.

Expand trial columns into weighted Slaters and projectors into group terms. At the cut let L denote the bra matrix and R the ket. Each term contributes
\[
 g=\det(LR),\qquad \rho=R(LR)^{-1}L,\qquad
 k=g\left[-h\,{\rm tr}(X\rho)+
 \sum V_{ab,ij}(\rho_{i\uparrow,a\uparrow}\rho_{j\downarrow,b\downarrow}
 -\rho_{i\uparrow,b\downarrow}\rho_{j\downarrow,a\uparrow})\right].
\]
Here \(\rho_{pq}=\langle c_q^\dagger c_p\rangle_{\rm transition}\). For a Gaussian trace cyclically ordered as \({\rm Tr}(H\Gamma(B))\), use \(g=\det(I+B)\), \(\rho=B(I+B)^{-1}\). Include non-Gaussian operator insertions through explicit Wick minors or generating sources. Include scalar phases, constant factors, basis coefficients and stabilization determinants in both sums. At singular overlaps evaluate unnormalized minors, since k can survive zero g. A derivative of a split propagator generally inserts a different operator.

For positive guide q relative to the base field law, average the full weighted integrands divided by q under the guided law. Divide both matrix means by the same similarly estimated scalar normalization if required, including the mean phase under absolute sampling. For normed columns use the same congruence \(D^\dagger(G,K)D\) with \(D_{ii}=G_{ii}^{-1/2}\) from ensemble norms. Never average per-path energy ratios in place of K. Preserve joint covariance through normalization, Hermitization and solving \(Kc=EGc\) on the frozen positive support of G. Report anti-Hermitian residuals before symmetrization, conditioning, null or indefinite directions, residuals, unresolved clusters and failures. No logarithmic time fit is needed.

Finite-time roots are Ritz values. Exact levels require an invariant span or a controlled approximation. Independently lock a same-definition finite-time reference and distinguish its comparison from comparison to the full sector Hamiltonian. Freeze basis, sectors, time and step errors, rank and matching rules, statistical and systematic tolerances, seeds, sample sizes, blocking, phase-denominator failure criteria, retries and stopping before sampling. Isolate both snapshots and seal outputs independently before authorized machine comparison. Account for every computable root, multiplicity, missing or extra root and failed attempt at each small size. Expand only after acceptance. No numerical feasibility or acceptance claim is made here.


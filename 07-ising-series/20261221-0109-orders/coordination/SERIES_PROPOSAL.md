# Independent blind methods review — N=5 fuzzy-sphere PQMC

**CLEAN.** This review uses only the supplied instructions and the five authorized, result-free source files. No historical results, numerical experiments, scientific imports, tests, external research, or file modifications were used. The environment rejected the read-only Git identification commands, so I cannot independently certify the branch or the requested commit hash.

## 1. Principal recommendation

The most promising construction is a **symmetry-reduced, nonnegative projector Monte Carlo representation**, with exact conditional integration of internal paths.

There is a particularly useful identity specific to this problem. At \(N=N_e=5\), each of the two prescribed trials evolves entirely within an orbital-singlet, exchange-parity sector of dimension **four**. Moreover, there is a natural basis in which the Hamiltonian in each sector is stoquastic and the corresponding trial has nonnegative coefficients.

This permits three distinct improvements.

- Eliminate the intrinsic sign problem by an exact change of representation.
- Eliminate Markov-chain autocorrelation through independent projector-path draws.
- Substantially reduce variance by analytically integrating the internal discrete paths conditional on a random expansion order.

The construction requires neither many-body diagonalization nor enumeration of the full many-body basis. All interaction matrix elements can be obtained directly from the ordered pair projectors in the contract.

I would prioritize this approach over tuning the current auxiliary-field proposal. I also give a compatible auxiliary-field construction below.

These are analytical proposals for independent review. They do not alter the frozen plan or authorize execution.

---

## 2. What the current algorithm controls

The prescribed quantity for parity \(p=\pm1\) is

\[
Z_p(\beta)=\langle T_p|e^{-\beta H}|T_p\rangle,
\]

\[
E_p(\beta)=
\frac{\langle T_p|e^{-\beta H/2}H e^{-\beta H/2}|T_p\rangle}
{Z_p(\beta)},
\qquad
\Delta(\beta)=E_-(\beta)-E_+(\beta).
\]

These are finite-projection total energies and their difference.

The source implements a complex Gaussian auxiliary-field representation. Writing the coherent overlap and insertion as \(D(X)\) and \(K(X)\), its sampling measure is proportional to

\[
g(X)|D(X)|,
\]

where \(g\) is the Gaussian field density. The energy estimator is consequently

\[
E=
\frac{\mathbb E_{|D|}\operatorname{Re}[K/|D|]}
{\mathbb E_{|D|}\operatorname{Re}[D/|D|]}.
\]

The coherent treatment of all odd-trial terms and the use of unnormalized cofactors are important features worth preserving.

### Mixing and intrinsic signal are separate problems

The intrinsic average phase is

\[
s=\frac{\int g(X)D(X)\,dX}
        {\int g(X)|D(X)|\,dX}.
\]

An improved Metropolis proposal leaves this quantity unchanged.

For a stationary chain, define

\[
Y=\operatorname{Re}(K/|D|)
-E\operatorname{Re}(D/|D|).
\]

The leading ratio-estimator variance has the form

\[
\operatorname{Var}(\widehat E)
\simeq
\frac{g_Y\operatorname{Var}(Y)}
{M s^2},
\]

where \(g_Y\) is the integrated autocorrelation factor and \(M\) is the retained volume.

There are therefore three separate opportunities.

| Intervention | Principal effect |
|---|---|
| Improved field proposals | Reduce \(g_Y\) |
| Conditional integration or improved estimators | Reduce \(\operatorname{Var}(Y)\) |
| Positive representation or exact cancellation before sampling | Improve \(s\) |

At fixed measurement volume, an approach addressing all three is especially attractive.

The existing imaginary identity-channel integration is already an example of eliminating an unnecessary source of phase fluctuations analytically. The small-\(N\) symmetry structure allows a much larger reduction.

---

## 3. The key small-\(N\) identity

### 3.1 Resolve the orbital singlets before sampling

Let \(V\) be the five-dimensional orbital angular-momentum \(l=2\) representation. Work temporarily in the original up/down basis and let \(k=N_\downarrow\).

The orbital representation at fixed \(k\) is

\[
\mathcal H_k=
\wedge^{5-k}V\otimes\wedge^k V.
\]

Since the filled orbital shell is a singlet,

\[
\wedge^{5-k}V\simeq(\wedge^k V)^*.
\]

The number of orbital singlets is consequently the dimension of the rotationally invariant endomorphisms of \(\wedge^k V\).

The only nontrivial decomposition needed is

\[
\boxed{\wedge^2 V_{2}=V_{1}\oplus V_{3}.}
\]

Both components occur once.

This gives the following exact representation count.

| \(k\) | Orbital-singlet multiplicity |
|---:|---:|
| 0 | 1 |
| 1 | 1 |
| 2 | 2 |
| 3 | 2 |
| 4 | 1 |
| 5 | 1 |

Exchange pairs \(k\) with \(5-k\). There is no self-paired occupation sector.

Thus

\[
\boxed{\dim\mathcal H_{L=0,p}=4}
\]

for each exchange parity.

This follows solely from angular-momentum representation theory and the particle number. It uses no Hamiltonian eigenvalues.

### 3.2 A useful basis for the four states

Use the collective flavor-spin operators

\[
S^-=\sum_i c^\dagger_{i\downarrow}c_{i\uparrow},
\qquad
S^+=(S^-)^\dagger.
\]

Let \(A_0\) be the filled up shell and define normalized states

\[
A_k=\frac{(S^-)^k}{k!\sqrt{\binom5k}}A_0.
\]

These form the completely symmetric flavor-spin multiplet with \(S=5/2\).

At \(k=2\), the orbital-singlet space has one additional normalized state \(B_2\), orthogonal to \(A_2\). It belongs to \(S=1/2\), because there is no additional singlet at \(k=1\).

Define \(B_3\) through flavor lowering with a consistent exchange convention.

For each parity, use

\[
|a_k^{p}\rangle=
\frac{|A_k\rangle+p\,\mathcal X|A_k\rangle}{\sqrt2},
\qquad k=0,1,2,
\]

and

\[
|b^{p}\rangle=
\frac{|B_2\rangle+p\,\mathcal X|B_2\rangle}{\sqrt2}.
\]

Here \(\mathcal X\) exchanges the physical flavors and fixes the vacuum, exactly as specified in the contract.

The four basis vectors are \(a_0,a_1,a_2,b\).

### 3.3 Both original trials become simple positive vectors

The even trial is the filled \(d_+\) shell. Expanding it in the collective-spin basis gives

\[
T_+=2^{-5/2}\sum_{k=0}^5
\sqrt{\binom5k}\,A_k.
\]

The coherent odd trial gives

\[
T_-=
2^{-5/2}\sum_{k=0}^5
\frac{5-2k}{\sqrt5}
\sqrt{\binom5k}\,A_k.
\]

After parity folding, their normalized coefficient vectors are

\[
\boxed{
t_+=\frac14
\begin{pmatrix}
1\\ \sqrt5\\ \sqrt{10}\\0
\end{pmatrix},
\qquad
t_-=\frac1{4\sqrt5}
\begin{pmatrix}
5\\3\sqrt5\\\sqrt{10}\\0
\end{pmatrix}.
}
\]

Every nonzero entry is positive.

This is one of the main advantages of projecting exchange parity analytically. The negative coefficients associated with the odd trial on the opposite side of the occupation distribution are incorporated into the basis itself.

All 25 original odd-trial bra–ket contributions are retained coherently through this identity.

---

## 4. Exact sign structure of the Hamiltonian

Write the interaction as \(U_{\mathrm{int}}\), using precisely the ordered up/down convention in the contract.

It preserves \(k\), orbital angular momentum and exchange parity. The transverse field is

\[
H_h=-h(S^++S^-).
\]

In the four-state basis, the Hamiltonian therefore has the form

\[
H_p=
\begin{pmatrix}
u_0&-\sqrt5h&0&0\\
-\sqrt5h&u_1&-\sqrt8h&0\\
0&-\sqrt8h&u_A-3ph&v\\
0&0&v&u_B-ph
\end{pmatrix}.
\]

The interaction parameters are

\[
\begin{aligned}
u_0&=\langle A_0|U_{\mathrm{int}}|A_0\rangle=0,\\
u_1&=\langle A_1|U_{\mathrm{int}}|A_1\rangle,\\
u_A&=\langle A_2|U_{\mathrm{int}}|A_2\rangle,\\
u_B&=\langle B_2|U_{\mathrm{int}}|B_2\rangle,\\
v&=\langle A_2|U_{\mathrm{int}}|B_2\rangle .
\end{aligned}
\]

The folded diagonal field terms follow from the central ladder matrix elements in the \(S=5/2\) and \(S=1/2\) multiplets. The physical exchange convention must be retained when deriving them.

The crucial observation is that the off-diagonal connectivity is a tree,

\[
a_0\longleftrightarrow a_1
\longleftrightarrow a_2
\longleftrightarrow b.
\]

Choose the otherwise arbitrary phase of \(B_2\) so that \(v\leq0\). This leaves both trial vectors unchanged.

Consequently,

\[
\boxed{(H_p)_{ij}\leq0\quad(i\ne j)}
\]

in both parity sectors.

This proves a nonnegative imaginary-time representation for the requested trials and Hamiltonian. It does not require a claim of positivity in the original determinant-field variables.

### Independent construction of the interaction block

There is a compact way to build the two-dimensional \(k=2\) singlet space without generating the many-body basis.

Describe a state by two down particles and two holes in the filled up shell. Let \(I,J\) denote ordered orbital pairs. Use the operator convention

\[
|I;J\rangle=
c^\dagger_{i\downarrow}c^\dagger_{j\downarrow}
c_{b\uparrow}c_{a\uparrow}|A_0\rangle,
\]

with pair ordering fixed consistently.

The singlet coefficient tensors are proportional to the rotational projectors on antisymmetric orbital pairs,

\[
Q_1=\frac{P^{\wedge}_1}{\sqrt3},
\qquad
Q_3=\frac{P^{\wedge}_3}{\sqrt7}.
\]

In an appropriate common particle–hole convention,

\[
A_2=\frac{\sqrt3Q_1+\sqrt7Q_3}{\sqrt{10}},
\]

and a normalized complement is

\[
B_2=\frac{\sqrt7Q_1-\sqrt3Q_3}{\sqrt{10}}.
\]

An overall sign of the complement remains free.

The antisymmetric pair projectors can be constructed from Clebsch–Gordan coefficients or polynomials in pair angular momentum. They are representation-theoretic objects independent of the interacting spectrum.

The interaction matrix elements then follow by contracting the source tensor \(U_{abij}\) with these small pair tensors, using the filled up shell as the particle–hole vacuum.

A useful independent identity for checking this contraction is that the symmetric-spin states have fully antisymmetric orbital pair wavefunctions. The \(J=4\) interaction therefore contributes zero within the \(A_k\) diagonal elements. The \(J=3\) contribution obeys

\[
\boxed{
u_{A_k}=k(5-k)\frac{7}{10}V_1.
}
\]

The reason is that the uniform antisymmetric orbital-pair density has dimension ten, of which seven dimensions belong to \(J=3\).

This identity supplies the \(A\)-sector diagonal elements directly. The \(B\)-sector element and its coupling can be obtained from the remaining small tensor contractions.

No exact interacting eigenstate is required anywhere in this construction.

---

## 5. Preferred traditional projector MC method

### Positive stochastic power projection with conditional path integration

Choose a scalar \(\lambda\) satisfying

\[
\lambda\geq\max_i(H_p)_{ii}
\]

and define

\[
R_p=I-\frac{H_p}{\lambda}.
\]

For positive \(\lambda\) meeting this condition, \(R_p\) is entrywise nonnegative.

The elementary identity

\[
e^{-\delta H_p}
=
\mathbb E_{n\sim\operatorname{Poisson}(\lambda\delta)}
[R_p^n]
\]

is exact.

Take the prescribed time mesh

\[
\delta=0.025,\qquad \beta=0.5.
\]

Each layer has its own Poisson order. The product of the layer transfer matrices gives a genuine stochastic power-projector representation of the original imaginary-time evolution.

Because every layer contains a power of the same \(R_p\), the sufficient statistic is simply the total expansion order

\[
N=\sum_\ell n_\ell,
\qquad N\sim\operatorname{Poisson}(\lambda\beta).
\]

The layer variables may therefore be integrated out conditional on \(N\).

### 5.1 Integrate the internal paths exactly

For a given expansion order define

\[
D_N=t_p^\mathsf T R_p^N t_p,
\]

\[
K_N=t_p^\mathsf T H_pR_p^N t_p.
\]

Then

\[
Z_p=\mathbb E[D_N],
\qquad
Z_pE_p=\mathbb E[K_N].
\]

The midpoint insertion is exact because \(H_p\) commutes with \(R_p\).

The same identity holds if the sampled order is separated into left and right halves,

\[
D_{L,R}=t_p^\mathsf T R_p^L R_p^R t_p,
\]

\[
K_{L,R}=t_p^\mathsf T R_p^L H_p R_p^R t_p.
\]

Conditional integration removes all uncertainty associated with the intermediate four-state paths. Only the stochastic expansion order remains.

The implementation is a short recurrence,

\[
w_0=t_p,\qquad w_{n+1}=R_pw_n,
\]

\[
D_n=t_p^\mathsf T w_n,
\qquad
K_n=t_p^\mathsf T H_pw_n.
\]

Only a four-component vector and the sparse Hamiltonian are needed.

This is a stochastic series projector with exact summation over internal labels. There is no matrix exponential, eigensolver or deterministic summation over all orders in the proposed estimator.

### 5.2 Positivity, normalization and support

Since the transfer matrix and trial are nonnegative,

\[
D_N\geq0.
\]

The denominator is an ordinary positive expectation. There is no phase reweighting.

The Poisson measure is normalized analytically. Hence the same retained draws estimate the absolute projected normalization and the energy numerator.

The zero coefficient on \(b\) causes no omission. That component enters through the transfer matrix whenever the Hamiltonian connects it to the trial-supported states.

If the corresponding coupling vanishes exactly, the disconnected component is irrelevant to the finite-projection quantity. It would still matter when making separate claims about asymptotic sector support.

### 5.3 Control the expansion-order fluctuations

The simplest Poisson proposal need not be the most efficient. A useful improvement is to separate the known scalar part of the Hamiltonian.

Choose a scalar \(a\) from the Hamiltonian coefficients alone and write

\[
H_p=aI-G_p,
\qquad G_p\geq0.
\]

For any positive proposal rate \(q\),

\[
e^{-\beta H_p}
=
e^{\beta(q-a)}
\mathbb E_{N\sim\operatorname{Poisson}(\beta q)}
\left[\left(\frac{G_p}{q}\right)^N\right].
\]

The corresponding weights are

\[
D_N=t_p^\mathsf T(G_p/q)^Nt_p.
\]

The prefactor must be restored for absolute normalization and cancels in the energy ratio.

An entirely source-derived choice can use a norm bound on \(G_p\), obtained from row sums. It requires no spectral information. With a rate at least as large as a suitable operator-norm bound, the powers cannot grow without bound.

The remaining importance-sampling problem is the spread of the positive denominator weights. Positivity alone does not guarantee small relative variance.

### 5.4 Why this can be substantially more accurate

There is an additional exact identity,

\[
\boxed{
K_N=aD_N-qD_{N+1}.
}
\]

It follows immediately from \(H_p=aI-G_p\).

Thus the projected energy can be expressed through two adjacent, highly correlated power moments,

\[
E_p=a-q\frac{\mathbb E[D_{N+1}]}
                      {\mathbb E[D_N]}.
\]

For numerical work, one should also evaluate the direct insertion and the centered influence function to avoid uncontrolled subtractive cancellation.

The energy noise is governed by

\[
K_N-E_pD_N
=
(a-E_p)D_N-qD_{N+1}.
\]

Where adjacent moments vary nearly proportionally, this centered quantity can fluctuate much less than the normalization itself.

This effect comes from the projector and the trial. It does not depend on successful mixing of a high-dimensional auxiliary-field chain.

### 5.5 Fixed measurement volume

A conceptual implementation would use the prescribed independent trial streams, discarding the first 64 independently generated projector realizations and retaining exactly 512 per trial.

No additional chains or nested stochastic averages are needed.

Independent order sampling gives zero population autocorrelation between distinct draws. The conditional contractions are deterministic work within each draw.

The finite-sample energy remains a ratio estimator and can have finite-sample bias. Normalization and the numerator separately are unbiased in this representation.

I cannot infer the attainable statistical error for 512 observations from the sources alone.

---

## 6. Auxiliary-field alternative

### 6.1 Exact symmetry restoration in the existing determinant formulation

A more conservative route retains the original single-particle Gaussian propagators.

Let \(P_p\) denote the projector onto the four-dimensional orbital-singlet parity sector. For a field layer \(B(X)\), define its exterior-space restriction

\[
C_p(X)_{\alpha\gamma}
=
\langle \alpha,p|\Gamma_5[B(X)]|\gamma,p\rangle.
\]

Here \(\Gamma_5\) denotes the five-particle action of the single-particle matrix.

When the field-averaged transfer operator preserves the relevant symmetries,

\[
P_p\overline B\,P_p=\overline B P_p,
\]

independence of the slice fields gives

\[
\mathbb E[
C_p(X_L)\cdots C_p(X_1)]
=
(P_p\overline B P_p)^L.
\]

Consequently, exact symmetry projection after every layer preserves the field-averaged finite-step target under this condition.

For the existing source, the symmetry covariance of the finite-step Gaussian average should be established explicitly, including the separately treated identity component.

The projected matrix elements can be obtained from Slater minors and the pair tensors above. No full Fock-space representation is needed.

Further exact variance reduction is available from conjugation averaging. With real Hamiltonian and real representation tensors, if the field law pairs each layer with its complex conjugate, one can replace

\[
C_p(X)\longrightarrow
\frac{C_p(X)+C_p(X)^*}{2}.
\]

The pairing is applied independently at the layer level. It integrates out the corresponding conjugation choices before multiplying layers.

This is stronger than taking the real part of a completed complex path.

It removes complex phase from the reduced matrices. Real negative weights may remain, so a sign-free claim would require a separate proof.

### 6.2 A positive auxiliary-field representation in the reduced space

A stronger alternative uses the stoquastic decomposition derived above.

Write

\[
H_p=D_p-A_p,
\]

where \(D_p\) is diagonal and \(A_p\) has nonnegative off-diagonal entries and zero diagonal.

Use the symmetric layer

\[
S_\delta=
e^{\delta A_p/2}
e^{-\delta D_p}
e^{\delta A_p/2}.
\]

Both outer factors are entrywise nonnegative.

Choose \(d\geq\max_i(D_p)_{ii}\) and define the real diagonal operator

\[
L_{ii}=\sqrt{2[d-(D_p)_{ii}]}.
\]

For a single standard real Gaussian \(x\),

\[
e^{-\delta D_p}
=
e^{-\delta d}
\mathbb E_x[e^{\sqrt\delta xL}].
\]

The auxiliary-field layer is consequently

\[
\boxed{
B_p(x)=
e^{-\delta d}
e^{\delta A_p/2}
e^{\sqrt\delta xL}
e^{\delta A_p/2}.
}
\]

Every matrix entry is nonnegative for every field realization. Both trials remain nonnegative.

This is a real continuous auxiliary-field decoupling in the exact symmetry-reduced representation, using one scalar Gaussian per layer.

It has the following properties.

- No determinant phase or signed coherent denominator.
- Only four propagated amplitudes.
- Independent Gaussian draws are possible.
- The same midpoint Hamiltonian insertion remains available.
- Absolute normalization is explicit, including the scalar factors.

A further exact layerwise improvement is

\[
e^{\sqrt\delta xL}
\longrightarrow
\cosh(\sqrt\delta xL).
\]

This integrates the Gaussian sign independently in every layer. The remaining random variable is its magnitude.

The replacement removes the term linear in \(\sqrt{\delta}\) from the stochastic fluctuation of each diagonal factor. For bounded \(L\), the residual per-layer fluctuation begins at order \(\delta\).

This is an analytically motivated reduction in auxiliary-field variance.

### Limitations of this auxiliary-field route

The Gaussian identity itself is exact. The symmetric separation of \(D_p\) and \(A_p\) generally introduces finite-step error.

It has a different discrete transfer operator from `ground.model`. It cannot automatically inherit the current discretization assessment.

A positive Gaussian representation can also develop broad positive weights with increasing projection length. Antithetic integration reduces this risk without providing a universal bound on relative error.

For these reasons, I favor the stochastic power projector for an independent continuous-target benchmark.

---

## 7. Further improvements without increasing the draw count

### Exact conditioning of the existing Gaussian measure

For any grouping of field variables \(X=(U,V)\), define

\[
\overline D(U)=\int g(V)D(U,V)\,dV,
\]

and similarly \(\overline K(U)\).

Then

\[
\int g(U)|\overline D(U)|\,dU
\leq
\int g(U,V)|D(U,V)|\,dU\,dV.
\]

The physical denominator is unchanged.

Therefore exact integration before taking the absolute value cannot worsen the intrinsic average phase as measured by its magnitude.

This gives a rigorous reason to prioritize symmetry projection, conjugation averaging and conditional integration over proposal adjustment.

The inequality does not independently guarantee smaller energy variance, because the insertion must also be controlled.

### Influence-function control variates

In the stochastic-order formulation, the Poisson proposal provides analytically known centered variables. For example,

\[
C_1=N-\mu,
\]

\[
C_2=N(N-1)-2\mu N+\mu^2,
\qquad \mu=\beta q.
\]

Their expectations vanish exactly.

A control may be subtracted from the numerator, denominator or centered insertion using coefficients derived independently from the source Hamiltonian and frozen before sampling.

An analytically chosen trial Rayleigh quotient is another natural centering quantity,

\[
E_T=t_p^\mathsf T H_pt_p.
\]

Using

\[
K_N=E_TD_N+(K_N-E_TD_N)
\]

can improve numerical conditioning. Mere algebraic centering does not reduce the statistical variance of an unchanged ratio. A genuine zero-mean control with a nonzero coefficient is needed for that.

I would avoid fitting control coefficients on the same small retained sample without a separate bias analysis.

---

## 8. Prospects as \(\beta\) increases

The small-\(N\) representation identities are independent of projection length.

| Property | Original complex AF formulation | Positive reduced projector |
|---|---|---|
| Intrinsic phase | Representation-dependent | Exactly positive denominator |
| Update correlation | Depends on field dynamics | Absent for independent order draws |
| Internal path variance | Sampled field-dependent propagation | Discrete paths integrated exactly |
| Remaining signal risk | Phase and magnitude fluctuations | Positive importance-weight fluctuations |
| Continuous-time bias | Requires assessment | Absent for exact Poisson expansion |
| Asymptotic projection | Requires separate support and projection analysis | Same requirement |

For the positive projector, increasing \(\beta\) broadens the expansion-order distribution and can make a poorly matched proposal inefficient.

There is nevertheless a useful analytical possibility. When a trial-supported dominant contribution controls adjacent transfer moments, the adjacent-moment ratio becomes progressively less sensitive to the sampled order. This can reduce energy fluctuations even while normalization becomes more difficult.

That statement is conditional. It is not a prediction about this benchmark.

The finite-\(\beta\) odd-minus-even difference remains distinct from the asymptotic spectral gap. A sign-free finite-time estimator cannot by itself establish the identity of the global ground state, odd-sector support or projection adequacy.

---

## 9. Independent verification priorities and pitfalls

The compact construction is particularly amenable to source-only algebraic review.

1. **Orbital representation.** Verify the antisymmetric pair decomposition and the singlet multiplicities without using an interacting Hamiltonian spectrum.

2. **Fermion convention.** Derive the hole-pair tensor phases from the physical creation and annihilation ordering. Changing between interleaved and flavor-blocked ordering requires the corresponding fermion permutation signs.

3. **Exchange folding.** Verify that the exchange operator fixes the vacuum and acts consistently on the \(S=1/2\) multiplet. An erroneous sign in the folded \(b\) diagonal term would change the odd-minus-even difference.

4. **Odd-trial coherence.** Verify the coefficient \(5-2k\) directly by expanding the in-place spinor replacements. Squaring the individual determinants before adding them changes the state.

5. **Interaction normalization.** Preserve the ordered up/down tensor, the distinct symmetric and antisymmetric pair projectors, and the absence of an additional factor of one half.

6. **Stoquastic gauge.** Apply a single consistent phase choice to the complement and its exchange partner. If the interaction coupling vanishes, there is no need to introduce an artificial connection.

7. **Absolute normalization.** Restore every scalar removed by energy shifting, field integration or importance sampling. Energy ratios alone cannot verify the projected norm.

8. **Energy insertion.** Retain the prescribed full Hamiltonian insertion. For a split transfer matrix, the derivative of the approximate projected normalization need not equal that midpoint observable.

9. **Statistical support.** Distinguish zero trial coefficients from zero propagated support and from a genuinely disconnected sector.

10. **Positive weight degeneracy.** Monitor the mathematical possibility of broad positive weights even when the sign problem has been eliminated.

### Compatibility with the frozen plan

The existing plan explicitly treats a constant phase as a zero-variance diagnostic failure and includes acceptance diagnostics for its Metropolis sweeps.

A genuinely sign-free independent sampler would have a structurally constant phase and no ordinary Metropolis acceptance statistic.

It therefore cannot simply replace the implementation while claiming completion of the existing B4 protocol. Artificial fluctuations, dummy rejections or invented uncertainty floors would invalidate the interpretation.

The continuous Poisson projector also has a different discretization structure from the frozen Gaussian sampler, even when organized on exactly the specified time mesh.

These distinctions require formal consideration before any implementation. I have made no modifications to the plan, thresholds or authorized stages.

---

## 10. Overall assessment

**The central opportunity is the four-dimensional orbital-singlet parity representation and its nonnegative path structure.** It addresses the source of the cancellation before sampling begins.

My preferred order of theoretical investigation is:

1. **Positive stochastic power projector with exact conditional path integration.** Strongest combination of intrinsic positivity, independent draws, explicit absolute normalization and continuous-target exactness.
2. **Positive reduced Gaussian auxiliary fields with layerwise antithetic integration.** Compact auxiliary-field alternative with a transparent variance-reduction mechanism and a separate finite-step analysis.
3. **Exact symmetry restoration within the original determinant auxiliary-field representation.** Closest conceptual continuation of the current implementation, with less certain residual sign and variance properties.

The first construction retains genuine Monte Carlo randomness in the projector expansion order while exploiting all the analytically available small-\(N\) structure. Its statistical dimension is exceptionally small, and its internal propagation can be checked independently using only pair tensors and collective-spin algebra.

This establishes a promising mathematical route to improved accuracy at the specified measurement volume. It establishes no numerical performance, no threshold outcome and no conclusion about the physical gap.
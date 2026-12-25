# Independent blind review of contact diagnostics and an analytic energy bound

## Independent blind review

**I recommend option (1), together with an inexpensive sensitivity check using the existing \(G,B,K\) matrices.** I would defer the unrestricted higher-moment calculation.

The contact measurement addresses the central ambiguity in interpreting the requested \(\Delta_S\). The two calibration channels already address a different question, namely the energy scale.

### 1. Contact matrix element — worthwhile

The Hamiltonian convention in `reference/dqcp_v2/ed.py:54–91` gives

\[
H=H_{\rm den}-g\mathcal V,\qquad
\mathcal V=-\partial_g H.
\]

Thus the proposed operator is physically motivated without knowing any target dimension.

For normalized variational states, measure

\[
y=(\mathcal V-\langle\mathcal V\rangle_0)|0\rangle,\qquad
m_N=|\langle S|y\rangle|,\qquad
w_N=\frac{m_N^2}{\|y\|^2}.
\]

These distinguish the absolute transition amplitude from the fraction of connected spectral weight captured by the candidate.

I independently obtain the normalization in `tower/plan.md`,

\[
R_N^2=\frac{N-1}{2},\qquad
f_N=\frac{N^2m_N}{(4\pi R_N^2)^2(2N-1)}.
\]

The adjacent-shell effective exponent is consequently

\[
d_N=-\frac{\log(f_N/f_{N-1})}
{\log(R_N/R_{N-1})}.
\]

This is a useful complementary probe because it requires neither protected energy calibration.

**Important limitations**

- The microscopic tuning operator can contain several continuum scalar operators.
- The trial space already contains contact-generated directions. A substantial overlap therefore provides supporting evidence with a built-in variational bias.
- The connected norm can be dominated by ultraviolet contributions. Small relative weight alone does not exclude the correct scalar.
- Adjacent-shell logarithmic slopes amplify finite-size corrections and amplitude errors. They are conditional effective exponents, with no automatic continuum interpretation.

### 2. A cheaper implementation of the contact measurement

There is a useful simplification specific to this Hamiltonian.

Define

\[
z=(H_{\rm den}-\langle H_{\rm den}\rangle_0)|0\rangle,
\qquad r_0=(H-E_0)|0\rangle.
\]

At \(g=1\),

\[
y=z-r_0.
\]

The density interaction preserves every flavor occupation and consequently preserves the unprojected excitation cap. It also commutes with the internal singlet projection.

Therefore,

\[
\begin{aligned}
m_N&=|\langle S|z\rangle-\langle S|r_0\rangle|,\\
\|y\|^2&=\|z\|^2+\|r_0\|^2
-2\operatorname{Re}\langle z|r_0\rangle .
\end{aligned}
\]

The existing \(K\) supplies the full residual norm. The mixed term needs one complete Hamiltonian insertion, for which the scalar orbital trace identity remains available.

This approach can avoid explicitly materializing the full additional excitation shell. Its actual runtime remains unverified.

The explicit small-shell implementation should independently evaluate \(\mathcal V\) directly and compare the amplitude, connected norm and mixed-term reconstruction.

### 3. What can safely be improved using \(G,B,K\)?

**An exact additional unrestricted Krylov step is generally impossible with these moments alone.**

For a normalized candidate \(\psi\), the Ritz problem in \(\{\psi,D\psi\}\) requires

\[
G'=\begin{pmatrix}1&\mu_1\\\mu_1&\mu_2\end{pmatrix},
\qquad
B'=\begin{pmatrix}\mu_1&\mu_2\\\mu_2&\mu_3\end{pmatrix}.
\]

The new energy needs \(\mu_3\), and its full residual generally needs \(\mu_4\). Replacing missing moments by projected products would discard precisely the leakage being investigated.

#### A valid inexpensive alternative

There is nevertheless a genuine variational improvement available from the first two moments.

Choose a fixed analytic upper bound \(\Lambda>\lambda_{\max}(D)\). A conservative choice is \(\Lambda=6U\), with \(U=2N-1\). Indeed, in the normalized coherent-orbital representation the local density interaction satisfies \(n(n-1)\le3n\), and half filling gives \(H\le6U I\), hence \(D\le5U I\).

On the existing retained metric space solve

\[
\boxed{(\Lambda B-K)c
=e_{\rm f}(\Lambda G-B)c.}
\]

This is exactly Rayleigh–Ritz in the implicitly transformed space

\[
(\Lambda I-D)^{1/2}\operatorname{span}(\Psi).
\]

In \(G\)-orthonormal coordinates, writing the first and second moments as \(b,k\), the transformed operator is

\[
b-(\Lambda I-b)^{-1/2}
(k-b^2)
(\Lambda I-b)^{-1/2}.
\]

Since \(k-b^2\succeq0\), every ordered absolute Ritz energy is nonincreasing in exact arithmetic while retaining its variational upper-bound property.

This provides a mathematically controlled sensitivity check with small dense matrices alone.

Apply it uniformly to both scalar roots and the J and T roots, using the same retained ranks and common vacuum. Report the resulting changes separately.

**It cannot certify improved gaps or scaling dimensions.** Differences of variational upper bounds have no corresponding general bound. The transformed states' full residuals also require additional information.

### 4. Recommended safeguards

| Check | Purpose |
|---|---|
| Same-\(N\) overlaps between depths and cuts using \(G\) | Detect changes in candidate identity hidden by stable energies |
| Full connected norm | Prevent artificially inflated spectral weights |
| Residual-to-connected-norm ratio | Expose sensitivity to the approximate vacuum |
| Degenerate-cluster summed weights | Avoid arbitrary eigenvector choices |
| Both protected calibrations | Preserve sensitivity to energy-scale assumptions |
| All adjacent valid shells | Prevent favorable-window selection |

Freeze these rules before any new execution. Retain the original depth-eight estimator and both calibration conventions. Do not use previous reference acceptance decisions to select shells for the new blind measurement. Preserve missing and ambiguous cases.

### Conclusion

The most useful inexpensive addition is the **contact transition amplitude, connected weight and conditional local-amplitude slope**, supplemented by the matrix-only variational check above.

Together they address scalar identity and sensitivity to omitted Hilbert-space directions. Neither establishes criticality, primary-state identity or a controlled infinite-volume scaling dimension. If stronger certification is required, an independently controlled enlargement of the physical trial space remains necessary.

**Review scope.** I inspected the authorized equations, capped C++ implementation, Ritz extraction, independent explicit validator and contact conventions. Git inspection was restricted, so I relied on the dispatcher's branch verification. No scientific code was executed, no files were changed, and no numerical outcomes or raw physical evidence were accessed. The proposed improvements are analytical recommendations and have not undergone numerical verification.

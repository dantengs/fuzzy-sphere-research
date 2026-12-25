# Independent source review of Hamiltonian conventions

# Independent blind audit — SO(5) fuzzy-sphere convention

**Verdict:** The reviewed implementations are algebraically consistent with the repository’s normal-ordered Hamiltonian at \(g=1\). I found no sign or factor error in their central two-body interaction. **Equivalence to the paper’s coupling convention remains unresolved.** The two supplied equations give different mappings unless their coefficients incorporate different normalization factors.

This distinction can change the physical model and therefore the inferred scaling dimensions.

## 1. Microscopic derivation

Write \(N\) for the number of orbitals per flavor and \(d=2N-1\) for the dimension of the maximum-angular-momentum orbital pair representation.

| Quantity | Convention |
|---|---|
| Single-particle angular momentum | \(s=(N-1)/2\) |
| Magnetic flux | \(2s=N-1\) |
| Internal flavors | \(4\), corresponding to \(N_{\rm fl}=1\) |
| Single-particle states | \(4N\) |
| Half-filled particle number | \(2N\) |
| Contact pair angular momentum | \(L=2s=N-1\) |
| Contact orbital components | \(2N-1\) |

These agree with docs/physics.md, lines 7–24 (`physics.md#L7`). The quantity called \(U=2N-1\) in the Ritz derivations is a representation dimension and energy shift. It must be distinguished from the paper’s interaction coupling \(U\).

### Orbital normalization

For fixed \(t=i+j\), define

\[
w_{ti}=\sqrt{\frac{\binom{N-1}{i}\binom{N-1}{t-i}}
{\binom{2N-2}{t}}},\qquad
A_{ab,t}=\sum_i w_{ti}c_{t-i,b}c_{i,a}.
\]

Vandermonde’s identity gives \(\sum_i w_{ti}^2=1\). For \(a<b\), each \(A^\dagger_{ab,t}|0\rangle\) is already normalized. No additional orbital exchange factor is needed.

### Internal symplectic convention

The supplied paper convention pairs flavors \(02\) and \(13\). Exchanging the last two flavors transforms its symplectic form into the repository convention

\[
\Omega_{03}=\Omega_{12}=1,\qquad
\Omega_{30}=\Omega_{21}=-1.
\]

This is a legitimate basis change, provided the generators, states and PH transformation are transformed consistently.

With \(P_t=A_{03,t}+A_{12,t}\), fermionic anticommutation gives

\[
\Delta_t=-2P_t,\qquad
\Delta_t^\dagger=-2P_t^\dagger,\qquad
\Delta_t^\dagger\Delta_t=4P_t^\dagger P_t.
\]

Both minus signs arise from the annihilation convention and \(J^\dagger=-J\). Their product is positive.

The normal-ordered density term gives

\[
\mathcal D=2\sum_{t,a<b}A^\dagger_{ab,t}A_{ab,t}.
\]

The factor two counts the two ordered flavor assignments. Thus the code implements

\[
\boxed{H_g=\mathcal D-g\mathcal V,\qquad
\mathcal V=\sum_tP_t^\dagger P_t.}
\]

## 2. Exact two-particle convention and mapping to the paper

At each contact orbital component, the six-dimensional antisymmetric flavor representation decomposes as \(\mathbf6=\mathbf1\oplus\mathbf5\).

In the ordered \(03,12\) subspace the code interaction is

\[
H_g^{(03,12)}
=
\begin{pmatrix}
2-g&-g\\
-g&2-g
\end{pmatrix}.
\]

The other four flavor-pair directions have coefficient 2. Consequently the exact two-particle pseudopotential coefficients are

\[
\boxed{h_{\mathbf5}=2,\qquad h_{\mathbf1}=2-2g.}
\]

These are analytical operator identities, independent of any calculated spectrum. At \(g=1\), the interaction is twice the quintet projector. This also explains the positive-semidefinite construction in the neutral validator.

The following mappings assume identical normalized orbital kernels and a density coefficient \(U\) multiplying \(:n^2:\).

| Supplied convention | Normal-ordered interaction | Repository coupling |
|---|---|---|
| Eq. (2), \(N_{\rm fl}=1\) | \(U\mathcal D-2V\mathcal V\) | \(g=2V/U\) |
| Eq. (7), literal full \(J\) contractions | \(U_0\mathcal D-4V_0\mathcal V\) | \(g=4V_0/U_0\) |

Therefore repository \(g=1\) corresponds respectively to

\[
\frac VU=\frac12,\qquad
\frac{V_0}{U_0}=\frac14.
\]

The two expressions are compatible if the coefficient in Eq. (7) absorbs the missing half, or if an equivalent normalization is included in the pseudopotential definition.

**The supplied description of Eq. (8) alone cannot establish which interpretation the paper uses.** A convention-independent specification would give the normalized singlet and quintet interaction coefficients directly. Their ratio determines

\[
g=1-\frac{h_{\mathbf1}}{h_{\mathbf5}}.
\]

I would avoid identifying the repository’s label \(V_0=1\) with the paper’s pairing pseudopotential until that conversion is established.

## 3. Normal ordering and energy shifts

For an area \(\mathcal A=4\pi R^2\) and normalized LLL wavefunctions, the contact conversion factor is

\[
\kappa_N=\frac{N^2}{\mathcal A(2N-1)}.
\]

Within the projected field algebra,

\[
\int dA\,n^2
=\kappa_N\mathcal D+\frac{N}{\mathcal A}\widehat N,
\qquad
\int dA\,\Delta^\dagger\Delta
=4\kappa_N\mathcal V.
\]

The density contraction is a one-body term. In repository density units its half-filled contribution is \(2d\). If the unprojected continuum product is intended, its coincident-point regularization must additionally be specified.

I also checked the auxiliary-field coefficients in propagator.py (`propagator.py#L235`). Their local Fierz decomposition has coefficients

\[
(1-g/4,-g/4,-g/4,g/4)
\]

for the density and three valley Pauli channels. Centering the density by two gives the half-filled generator \(H_g-2dI\), consistent with states.py (`states.py#L55`) and reference.py (`reference.py#L58`).

The direct Ritz implementations instead use \(H_g/d-I\) or \(H_g-dI\). These shifts are consistent after restoring the energy units.

## 4. Independent implementation comparison

| Source | Construction | Static assessment |
|---|---|---|
| ed.py (`ed.py#L54`) | Six pair-removal matrices, density coefficient 2, coherent positive pair sum | Consistent |
| wick.py (`wick.py#L64`) | Explicit normal-ordered flavor vertices | Consistent |
| projected.py (`projected.py#L56`) | Integer-weighted CAR transitions | Consistent |
| orbit.cpp (`orbit.cpp#L183`) | Special diagonal coefficient 1, ordinary coefficient 2, crossed coefficient −1 | Consistent |
| neutral.py (`neutral.py#L172`) | Five positive channels | Consistent |
| independent.py (`independent.py#L137`) | Density minus coherent pair channel | Consistent |
| explicit.py (`explicit.py#L145`) | Flavor-major CAR basis with signed coordinate bridge | Consistent |
| response.cpp (`response.cpp#L9`) | Separate contact and density insertions | Consistent |

In particular, the five-channel construction implements the exact identity

\[
H_1=\sum_t\left[
(A_{03,t}-A_{12,t})^\dagger(A_{03,t}-A_{12,t})
+2\sum_{ab\notin\{03,12\}} A^\dagger_{ab,t}A_{ab,t}
\right].
\]

The two full-neutral constructions also enumerate equivalent charge sectors. One uses \(N_0=N_3,\ N_1=N_2\). The other fixes the two independent spin and valley occupations. At half filling these constraints coincide.

The capped solver restores the outer transitions beyond the excitation cutoff in orbit.cpp, lines 438–470 (`orbit.cpp#L438`). Its explicit validator independently reconstructs unrestricted \(H\) and \(D^2\) actions. The analytical structure supports the claimed full-space residual construction.

## 5. Particle–hole symmetry and dimension calibration

The raw PH map is

\[
c^\dagger_{if}\longmapsto
(-1)^{N-1-i}\epsilon_f
c_{N-1-i,\bar f},
\]

with \(\epsilon=(+,+,-,-)\) and \(\bar f=3-f\).

Normal ordering its transformed interaction gives

\[
\mathcal P H_g\mathcal P^{-1}
=H_g+(6-g)d\left(2-\frac{\widehat N}{N}\right).
\]

Hence PH is exact at half filling for every \(g\). PH symmetry alone cannot detect an incorrect coupling ratio.

In the neutral \(M=0\) sector, the fermionic signs reduce to a common phase, consistent with the reverse-complement implementation in neutral.py (`neutral.py#L113`).

| Channel | \(\ell\) | Internal \(C_2\) | Raw PH relative to vacuum | Physical parity |
|---|---:|---:|---:|---:|
| S | 0 | 0 | + | + |
| J | 1 | 3 | − | + |
| T | 2 | 0 | + | + |

Physical parity includes \((-1)^\ell\), as implemented in ed.py (`ed.py#L249`).

The stress seed is the PH-even pairing quadrupole. On the projected filled shell it equals minus the corresponding full-energy quadrupole at \(g=1\). This identity generally fails on an improved vacuum. The neutral implementation correctly distinguishes them. The separately named `tensor_T` in `operators.py` is an internal tensor and must not be substituted for this spatial stress channel.

For gaps \(s,j,t\) computed from a common vacuum,

\[
\widehat\Delta_S^{(J)}=2s/j,\qquad
\widehat\Delta_S^{(T)}=3s/t.
\]

A common additive shift or positive multiplicative energy conversion cancels. Changing \(g\) generally changes the eigenstates and gap ratios. Neither calibration can remove a coupling-convention error.

The response normalization in observe.py (`observe.py#L104`) is consistent with the local \(P^\dagger P\) field. The full paper-defined \(\Delta^\dagger\Delta\) carries an additional factor four. This affects absolute matrix elements and cancels from logarithmic slopes when applied consistently.

## 6. Bugs and qualification risks

**1. Spatial-axis convention mismatch.** model.py, lines 111–115 (`model.py#L111`) assigns the north pole to orbital \(i=0\), whose declared magnetic quantum number is \(-s\). Integrating its stated \(z=\cos\theta\) gives the opposite sign from the \(Y_{10}\) formula in operators.py, line 166 (`operators.py#L166`). An explicit reversed-axis convention resolves this. Signed odd-rank matrix elements require care. The rotationally invariant Hamiltonian, even quadrupole and squared overlaps are unaffected.

**2. Matrix-input broadcasting defect.** neutral.py, lines 196–214 (`neutral.py#L196`) multiplies one-dimensional row weights directly by pair-action arrays. For multiple input columns this can fail or broadcast along the wrong dimension. `stress()` already handles this correctly. The inspected diagnostic callers use individual vectors, so I found no evidence that the defect affects those calls.

**3. Incomplete sensitivity coverage.** cap_audit.py, lines 117–130 (`cap_audit.py#L117`) compares absolute energies, signed residual squares and dimension ratios across variants. It does not independently threshold the three gaps. Subtraction can amplify otherwise small absolute-energy discrepancies. Direct gap comparisons would strengthen the audit.

**4. Shared-convention risk.** The independent neutral methods provide meaningful algorithmic cross-checks, but both start from the same repository interaction convention. Both native summation orders also share the orbital and rotation kernels. Agreement cannot establish the paper’s normalization or exclude every common-mode programming error.

I found no target-spectrum lookup or reference-eigenvector injection in the reviewed solver kernels.

## 7. Recommended decisive blind check

I recommend a separate, preregistered **two-particle and small-neutral-space audit**.

1. **Construct an independent microscopic operator** directly from the supplied \(4\times4\) symplectic matrix, normalized LLL coherent orbitals and literal ordered field products. Avoid importing the repository pair kernels or flavor tables. Freeze both candidate paper conventions independently.
2. **Check the complete two-particle matrix** for each declared size, including the crossed \(03\leftrightarrow12\) signs, orbital normalization, singlet/quintet projectors and contact complement. This is inexpensive and directly detects factor errors without any many-body spectral target.
3. **Use small shells \(N=3,4,5\)** to reconstruct the identical analytic trial columns in an unrestricted neutral basis. Compare every entry of \(G,B,K\), the PH and Casimir defects, and full signed residual squares before comparing roots. Including \(N=5\) exercises the additional scalar seed construction.
4. **In a separately sealed reference stage**, resolve the unrestricted symmetry sectors and compare the fixed trial spaces against them. Retain missing roots and complete degenerate clusters. Introduce deliberate factor-two, crossed-sign and omitted-outer-transition negative controls to establish that the checks detect those errors.
5. **Require independent source and raw-output review after each stage**, with separate snapshots, immutable hashes, predeclared tolerances and no reference feedback to trial construction.

The interpretation is straightforward. A two-particle discrepancy identifies a microscopic convention or implementation error. Agreement there followed by a projected-matrix discrepancy identifies a projection, CAR or moment implementation problem. Agreement through the identical trial-space calculation, followed by disagreement with the unrestricted symmetry-resolved calculation, isolates variational limitations at the tested sizes.

A small residual alone cannot certify that the lowest state in a sector was found.

---

**Review status:** Source-level mathematical review completed. Git branch inspection was restricted, so I relied on the dispatcher’s verification. I used only whitelisted sources and the supplied paper formulae. No scientific code was executed, no files were changed, and no physical results or raw outcomes were inspected. Numerical and raw-outcome verification therefore remain unperformed in this review.

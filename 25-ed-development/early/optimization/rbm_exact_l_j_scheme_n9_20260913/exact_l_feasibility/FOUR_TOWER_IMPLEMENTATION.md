# Four-tower exact-L implementation contract

Project state: `rbm-exact-l-n9-v1`

Status: mathematical/data interface frozen for the first charge-resolved backend. This document does not claim that the backend exists. The N=9 character census remains dimension evidence only.

## 1. Fixed conventions

There are `N` orbitals in one Landau-level shell,

\[
j=(N-1)/2,\qquad K=2j=N-1,
\]

where `K` is the physical angular momentum of the maximal-J pair used by the DQCP Hamiltonian.

All code-level angular momenta and projections are **doubled integers**:

```text
two_j = N - 1
two_K = 2 * (N - 1)
D(two_J) = two_J + 1                 # physical dimension 2J+1
phase(p) = (-1)^p                    # p must be an integer
```

Thus a physical integer tensor rank `k` is stored as `two_k=2k`, and a component `q` as `two_q=2q`. Every triangle guard must also require even triangle parity, for example

```text
abs(two_J1-two_J2) <= two_J3 <= two_J1+two_J2
iszero((two_J1+two_J2+two_J3) % 2)
```

Use the paper's Condon--Shortley CG routine and Wigner--Eckart convention without modification:

\[
\langle J'M'\alpha'|T^k_q|JM\alpha\rangle
=\frac{C(JM,kq|J'M')}{\sqrt{2J'+1}}
\langle J'\alpha'||T^k||J\alpha\rangle .
\tag{1}
\]

The authoritative global Fock order is FuzzifiED's orbital-major order

```text
global_mode(orbital, flavour) = 4*orbital + (flavour-1)   # zero based
```

and a written monomial is applied rightmost first. The internal graded tensor-product leaf order is frozen to

```text
(1, 3, 2, 4) = cluster13 followed by cluster24.
```

Changing this order changes Jordan--Wigner phases and is an interface change.

## 2. Tower data and four-tower channel

For one flavour, retain the paper's decomposition

\[
\wedge^n V_j=\bigoplus_{J,\alpha=1}^{m(n,J)}V_J .
\]

`TowerBlock(n,two_J)` contains:

```text
n::Int
two_J::Int
mult::Int
hw::Matrix{Float64}       # M=J Slater rows x alpha columns
```

Here `hw` is the actual definition of the multiplicity label `alpha`; all RMEs made during a run must use the same cached `hw`. A platform-independent choice inside a multiplicity space is not required for the first backend because the truth comparison uses the corresponding explicit isometry.

The basis state is

\[
|[((n_1J_1\alpha_1,n_3J_3\alpha_3)J_{13}),
((n_2J_2\alpha_2,n_4J_4\alpha_4)J_{24})]LM\rangle .
\tag{2}
\]

The minimal channel record is

```text
FourChannel(
    n1,n3,n2,n4,
    two_J1,two_J3,two_J2,two_J4,
    two_J13,two_J24,
    m1,m3,m2,m4,
    offset
)
```

and is emitted only if

```text
0 <= nf <= N
n1+n3+n2+n4 == 2N
n1-n3 == q1
n2-n4 == q2
triangle(J1,J3,J13)
triangle(J2,J4,J24)
triangle(J13,J24,L)
```

Sort channels lexicographically in exactly the displayed field order. Each channel contributes

\[
m_1m_3m_2m_4
\]

states. With one-based `alpha`, define zero-based cluster multiplicity indices

```text
r13 = (alpha3-1) + m3*(alpha1-1)       # alpha3 fastest
r24 = (alpha4-1) + m4*(alpha2-1)       # alpha4 fastest
index = offset + 1 + r24 + (m2*m4)*r13
```

so a channel vector reshapes as `X[m24,m13]`, with `m13=m1*m3` and `m24=m2*m4`. This order makes every factorized task

```text
Y += coef * R24 * X * transpose(R13)
```

where `R13` and `R24` have row=output and column=input. `transpose`, not `adjoint`, is correct in the forward application; conjugation belongs in the construction of an adjoint task.

The sector dimension is the cumulative final offset. It must equal the independent highest-weight count `D(M=L)-D(M=L+1)`. In the N=4 half-filled `q00,L=0` acceptance sector it must be `26`.

## 3. Leaf RMEs

The first implementation needs only these leaf caches:

```text
rme_t(n,two_lambda,two_Jout,two_Jin)       # even density tensor
rme_create1(n,two_Jout,two_Jin)           # a^dagger, rank j
```

Use the existing `stretched` construction for both. For any tensor of doubled rank `two_k`, choose `two_q=two_Jout-two_Jin` and compute

\[
R_{out,in}=U_{out}^{\dagger}T^k_qU_{in}
\frac{\sqrt{D(2J_{out})}}
{C(J_{in}J_{in},kq|J_{out}J_{out})}.
\tag{3}
\]

This is an exact restatement of `JScheme.stretched`. Return `nothing` when an occupancy is invalid, a tower multiplet is absent, the rank triangle fails, the required component orbital is absent, or the stretched CG is zero.

The density tensor is fixed to the paper's definition

\[
T^\lambda_\mu(f)=\sum_{m_1m_2}
(-1)^{j+m_2}C(jm_1,j{-}m_2|\lambda\mu)
c^\dagger_{m_1f}c_{m_2f}.
\tag{4}
\]

The single-particle creation RME uses `a^dagger_q` with `two_q=two_Jout-two_Jin`. No `sqrt(1/2)` occurs in a distinct-flavour pair.

## 4. Cluster RMEs

For a cluster `(a,b)` in that order, store the multiplicity index with `alpha_b` fastest. Let

\[
\mathcal N(J_c',J_c;k)=
\sqrt{D(2J_c)D(2J_c')D(2k)}.
\]

### 4.1 One-body tensor on one cluster leaf

For a density tensor acting on the first leaf and identity on the second,

\[
\begin{aligned}
R^{(c)}_{a;k}
={}&\sqrt{D(2J_c)D(2J_c')D(2k)D(2J_b)}\\
&\times
\begin{Bmatrix}
J_a&J_b&J_c\\ k&0&k\\J_a'&J_b&J_c'
\end{Bmatrix}
\operatorname{kron}(R^{(a)}_k,I_b).
\end{aligned}
\tag{5}
\]

For a tensor on the second leaf,

\[
\begin{aligned}
R^{(c)}_{b;k}
={}&\sqrt{D(2J_c)D(2J_c')D(2k)D(2J_a)}\\
&\times
\begin{Bmatrix}
J_a&J_b&J_c\\0&k&k\\J_a&J_b'&J_c'
\end{Bmatrix}
\operatorname{kron}(I_a,R^{(b)}_k).
\end{aligned}
\tag{6}
\]

The braces are the standard 9j; the implementation passes the nine entries as doubled integers in row-major order. Equations (5)--(6) are even operators and carry no fermion grading. They are zero unless the spectator `(n,J,alpha)` is identical, both cluster triangles exist, the active leaf rank triangle exists, and the 9j and leaf RME are nonzero.

### 4.2 Distinct-flavour pair creation

Fix, for `a<b`,

\[
A^\dagger_{ab;KQ}=\sum_{m_am_b}
C(jm_a,jm_b|KQ)c^\dagger_{m_a a}c^\dagger_{m_b b}.
\tag{7}
\]

For the only pair clusters used by `Hpair`, `(a,b)=(1,3)` or `(2,4)`, this orientation agrees with the frozen leaf order inside the cluster. Its reduced cluster matrix is

\[
\begin{aligned}
R^{+,c}_{out,in}={}&(-1)^{n_{a,in}}
\mathcal N(J_{c,out},J_{c,in};K)\\
&\times
\begin{Bmatrix}
J_{a,in}&J_{b,in}&J_{c,in}\\
j&j&K\\
J_{a,out}&J_{b,out}&J_{c,out}
\end{Bmatrix}
\operatorname{kron}(R^+_a,R^+_b).
\end{aligned}
\tag{8}
\]

The grading `(-1)^n_a` is mandatory: in an ordered two-tower Fock product the second creation operator crosses the `n_a` occupied modes of the first tower. This is the same rule used at `O2Scheme.jl:516-557`.

Equation (8) is zero unless

```text
n_a,out = n_a,in + 1
n_b,out = n_b,in + 1
0 <= n_a,in,n_b,in < N
leaf creation triangles pass
cluster input/output triangles pass
triangle(Jc_in,K,Jc_out)
9j != 0 and both leaf RMEs exist
```

Define the tensorial annihilator

\[
\widetilde A^K_q=(-1)^{K-q}A^K_{-q}.
\tag{9}
\]

With convention (1), do not build a second hand-written grading rule. Derive its RME from pair creation:

\[
R^{-,c}_{low,top}=
(-1)^{K+J_{c,low}-J_{c,top}}
\left(R^{+,c}_{top,low}\right)^\dagger .
\tag{10}
\]

The code exponent is `(two_K+two_Jc_low-two_Jc_top)/2`, which is integral by the triangle rule. Reversing the sign of the `Jc` difference gives the same parity here because a pair changes particle number by two, but the displayed form is the standard adjoint convention. Equation (10) has no extra dimension ratio in convention (1). The explicit `stretched` construction of (9) is the acceptance check for this identity.

### 4.3 Pair projector within a cluster

For fixed external cluster angular momentum `Jc`,

\[
P^{(c)}_{out,in}=\langle out|\sum_Q A^\dagger_{KQ}A_{KQ}|in\rangle
=\frac{1}{D(2J_c)}\sum_{low}
R^{+,c}_{out,low}\left(R^{+,c}_{in,low}\right)^\dagger .
\tag{11}
\]

The sum covers every allowed two-particle-lower cluster channel, including its leaf angular momenta, `Jc_low`, and multiplicities. It vanishes unless `Jc_out=Jc_in`. Equation (11) is the cluster analogue of `JScheme.pair_scalar`.

## 5. Outer scalar contraction

Never use a normalized tensor dot implicitly. The backend scalar is exactly

\[
T^k\!\cdot U^k\equiv\sum_q(-1)^qT^k_qU^k_{-q}.
\tag{12}
\]

For fixed total `L`, its coefficient multiplying the two cluster RMEs is

\[
S=(-1)^{J_{13,in}+J_{24,out}+L}
\begin{Bmatrix}
J_{13,out}&J_{24,out}&L\\
J_{24,in}&J_{13,in}&k
\end{Bmatrix}.
\tag{13}
\]

In doubled-integer code this is exactly

```text
scalar_coef(two_J13_out,two_J24_out,
            two_J13_in,two_J24_in,two_L,two_k) =
    phase((two_J13_in+two_J24_out+two_L)/2) *
    sixj(two_J13_out,two_J24_out,two_L,
         two_J24_in,two_J13_in,two_k)
```

There is no additional dimension factor in (13), because all such factors are already in the cluster RMEs under convention (1). The coefficient is zero unless both outer input/output triangles and both cluster rank triangles hold.

The only first-version task type needed is therefore

```text
ScalarTask(out_channel, in_channel, coef, R13, R24)
```

with the application rule in Section 2. An exact adjoint task is

```text
(in_channel, out_channel, conj(coef), adjoint(R13), adjoint(R24)).
```

## 6. Hamiltonian assembly

The authoritative pair identities are

\[
H_{den}=2U_0\sum_{f<g}\sum_Q A^\dagger_{fg;KQ}A_{fg;KQ},
\tag{14}
\]

\[
H_{pair}=V_0\sum_Q(A^\dagger_{13;KQ}+A^\dagger_{24;KQ})
(A_{13;KQ}+A_{24;KQ}).
\tag{15}
\]

The package input uses reversed ordered pairs `(3,1)` and `(4,2)`. In general

\[
A^\dagger_{gf;J}=(-1)^{2j-J+1}A^\dagger_{fg;J};
\]

at the maximal channel `J=2j` each reversed pair is minus its canonical `(1,3)` or `(2,4)` form. The common minus cancels in (15), as already checked by the authoritative N=4 Terms oracle.

For `(13)` and `(24)`, use (11). They enter `Hden` with `2U0` and `Hpair` with `V0`.

For the four cross-cluster density pairs `(12),(14),(23),(34)`, reuse the paper's coefficient projection. Define once

```text
p_lambda = pandya_coefficients(N, ((two_K, 2.0),))
```

so that for each distinct pair

\[
2\sum_QA^\dagger_{fg;KQ}A_{fg;KQ}
=\sum_\lambda p_\lambda\sum_\mu(-1)^\mu
T^\lambda_\mu(f)T^\lambda_{-\mu}(g).
\tag{16}
\]

Build each active leaf into its cluster with (5) or (6), join the two cluster tensors with (13), and multiply by `U0*p_lambda`. The coefficient-tensor projection residual remains a hard gate (`<1e-12` at N=4); no normal-ordering shift is added.

For the oriented transfer from cluster `24` to cluster `13`, equations (9) and (12) give

\[
\sum_QA^\dagger_{13;KQ}A_{24;KQ}
=(-1)^K\sum_Q(-1)^Q
A^\dagger_{13;KQ}\widetilde A_{24;K,-Q}.
\tag{17}
\]

Thus its `ScalarTask` coefficient is

```text
V0 * phase(two_K/2) * scalar_coef(...,two_K)
```

with `R13=Rplus13` and `R24=Rminus24`. The occupancy edge is

```text
(n1,n3,n2,n4) -> (n1+1,n3+1,n2-1,n4-1).
```

There is **no additional cross-cluster Jordan--Wigner factor**: each cluster pair tensor has even fermion parity, so the parity string across cluster `13` is squared. The two mandatory gradings are already (i) the `(-1)^n_a` inside each pair RME and (ii) `(-1)^K` converting the componentwise annihilator to the tensorial annihilator. Generate `A24^dagger A13` only as the algebraic adjoint task. This pins Hermiticity even if a later complex operator is introduced.

## 7. Signed isometry to the N=4 truth basis

The tensor-product basis is not identified with the FuzzifiED bit basis by an unsigned permutation. For leaf bitmasks `(s1,s3,s2,s4)`, form the list of occupied FuzzifiED mode numbers by concatenating the leaves in frozen order `(1,3,2,4)`, with orbitals ascending inside each leaf. If `I` is the inversion count of that list relative to ascending orbital-major mode order, then

\[
|s_1\rangle\otimes|s_3\rangle\otimes|s_2\rangle\otimes|s_4\rangle
\mapsto (-1)^I|s_{global}\rangle .
\tag{18}
\]

Equivalently, for `tau=(1,3,2,4)`,

\[
I=\sum_{r<s}\sum_{k\in s_{\tau_r}}\sum_{l\in s_{\tau_s}}
\mathbf 1[,4k+(\tau_r-1)>4l+(\tau_s-1),].
\]

This microstate-dependent inversion count is the implementation; do not replace it with an occupancy-only parity.

To construct one exact-CG truth column at `M=L`:

1. Generate every leaf `|n_f,J_f,alpha_f,m_f>` from its cached highest-weight column by normalized lowering,
   `J_-|Jm> = sqrt((J+m)(J-m+1)) |J,m-1>`.
2. Multiply the three CG coefficients

   \[
   C(J_1m_1,J_3m_3|J_{13}M_{13})
   C(J_2m_2,J_4m_4|J_{24}M_{24})
   C(J_{13}M_{13},J_{24}M_{24}|LL).
   \]

3. Map every leaf product to the global bit state with (18) and accumulate.

Collecting all channel columns gives `Utree`. At N=4, `q00,L=0`, the required checks are

```text
size(Utree) == (286, 26)
norm(Utree' * Utree - I) < 1e-12
norm(Lplus * Utree) < 1e-11
```

The strongest componentwise truth path uses the exported authoritative terms:

```text
states, Hm = matrices_from_terms(N=4, Ne=8, two_M=0, q1=0, q2=0, terms)
Hden_truth  = Utree' * Hm["Hden"]  * Utree
Hpair_truth = Utree' * Hm["Hpair"] * Utree
```

and requires the dense matrices assembled from the four-tower tasks to agree elementwise in this same basis. Use relative Frobenius tolerance `1e-11` for the first implementation.

An especially diagnostic transfer-only comparison is available without modifying the oracle. For every `two_Q`, `fe_pair_creation_matrix` returns target-by-source matrices `C13_Q` and `C24_Q` with a common source. Form

\[
H^{m}_{13\leftarrow24}=\sum_Q C13_Q(C24_Q)^\dagger,
\tag{19}
\]

select one input/output occupancy channel, and compare

```text
Uout' * Hm_13_from_24 * Uin
```

against the single directional task from (8), (10), (13), and (17). This isolates all four possible errors: the intra-cluster `(-1)^n`, the `(-1)^K` tilde conversion, the 9j dimension factor, and the outer 6j phase.

As a basis-independent fallback, compare `eigvalsh(Hden_J)` and `eigvalsh(Hpair_J)` with `build_n4_oracle().projected_hden` and `.projected_hpair`, then compare `eigvalsh(U0*Hden_J+V0*Hpair_J)` at two non-proportional `(U0,V0)` choices. The stored oracle already pins `286 -> 26`, authoritative term equality, Hermiticity, Cartan conservation, pair-transfer edges, and rotation.

If matrix comparison is made through the oracle's SVD highest-weight basis `Uhw` rather than directly through the m-scheme matrices, first form the unitary overlap `Q=Uhw' * Utree` and require

```text
Htree == Q' * Hhw * Q.
```

The stored projected-matrix hash is not a portable acceptance target because the SVD multiplicity gauge may rotate.

## 8. Copy map from the paper code

Copy or extract these pieces, keeping their numerical checks:

- `JScheme.jl:45-181`: doubled-argument CG, 3j, 6j, caches.
- `JScheme.jl:194-315`: signed Slater action, one-tower blocks, highest-weight kernels, multiplicities.
- `JScheme.jl:320-384`: Wigner--Eckart convention, `t_terms`, and `stretched`.
- `JScheme.jl:519-545`: pair RME cache pattern and `pair_scalar` normalization.
- `JScheme.jl:551-675`: coefficient-tensor Pandya projection and `scalar_coef`.
- `JScheme.jl:677-721`: explicit-CG truth implementation for `scalar_coef`.
- `JScheme.jl:726-755`: 9j and single-particle creation/tilde-annihilation RMEs.
- `JScheme.jl:842-848,921-977,986-1035`: factorized task record, task generation, and two-sided contraction kernel.
- `O2Scheme.jl:264-294,326-360`: path/frame indexing and cached algebraic adjoints.
- `O2Scheme.jl:516-570`: coupled odd-by-odd 9j factor, `(-1)^n` grading, and explicit reverse task.
- `O2Scheme.jl:646-706`: explicit-CG reference for a nested coupling coefficient.
- `O2Scheme.jl:713-748,772-823`: dense and iterative execution of the same task data.
- `O2Scheme.jl:1074-1168`: formula, brute-force, and FuzzifiED validation pattern.
- `dqcp_n4_oracle.py:40-138,273-363,367-554`: orbital-major basis, highest-weight truth projection, pair-channel identity, component matrices, and stored acceptance data.

Do not copy `JScheme.Sector`, `O2Sector`, the O(2) contraction shifts, or their model-specific occupancy rules.

## 9. First implementation boundary

The first deliverable is only:

```text
four-tower charge-resolved channels
+ leaf/cluster RME caches
+ Hden/Hpair ScalarTasks
+ dense and matvec paths
+ Utree truth isometry at N=4
```

Acceptance requires, in order:

1. channel dimension `26` and `Utree` orthonormal/highest-weight checks;
2. every directional transfer block matches (19);
3. componentwise `Hden` and `Hpair` matrix equality;
4. Hermiticity and `[H,Lplus]=0` inherited through the truth projection;
5. spectra equal the independent N=4 L2-selected oracle.

Only after these pass should N=6 and N=8 be attempted. Compact `C/D8/X`, reduced `C2_Sp`, SO(5) copy labels, and rectangular observables are deliberately deferred; they do not belong in the minimum N=4 Hamiltonian interface. N=9 is blocked until the N=8 multiplicity-bearing regression passes.

## Status delta

**COMPLETED:** Froze the doubled-j, four-channel/index, leaf/cluster RME, outer scalar, fermion grading, adjoint-task, signed-isometry, and N=4 truth interfaces.

**EVIDENCE:** The formulas are direct compositions of the paper's verified `stretched`, coupled 9j, and `scalar_coef` conventions. The authoritative N=4 oracle supplies orbital-major component matrices and a 26-dimensional L=0 truth space.

**NEW_CONCLUSIONS:** With leaf order `(1,3,2,4)`, cross-cluster pair transfer needs no occupancy-dependent outer string: both cluster tensors are even. Its nontrivial phases are the intra-cluster `(-1)^n` and the component-to-tilde `(-1)^K`. One generic two-sided `ScalarTask` is enough for every first-version term.

**CHANGED_ASSUMPTIONS:** A general four-body 12j engine and a full discrete/SO(5) basis are not prerequisites for the first full-model backend. They remain outside the N=4 acceptance milestone.

**UNRESOLVED:** No four-tower source implementation exists yet; N=6/N=8 regressions, compact internal symmetries, reduced `C2_Sp`, SO(5) copies, and rectangular operators remain open.

**NEXT_ACTION:** Implement the records and formulas above, then make the transfer-only equation (19) the first matrix-element gate before assembling the full N=4 Hamiltonian.

**VALIDATION_RUN:** Existing `exact_l_oracle` suite rerun with `python -B -m unittest -v`: 17/17 PASS in 24.6 s. An independent direct-CG check of equation (10) covered 145 allowed integer-rank/same-parity cases with worst error `2.22e-16`. No backend test was claimed.

**CONFIDENCE:** High for channel/index and reused scalar conventions; medium-high for the newly frozen four-tower phase composition until equation (19) passes numerically.

**FILES_CHANGED:** `exact_l_feasibility/FOUR_TOWER_IMPLEMENTATION.md` only.

# Exact-total-ℒ J-scheme feasibility for the four-flavour SO(5) DQCP

Project state: `rbm-exact-l-n9-preflight-v1`

Scope: representation-theory and source audit only; no cluster job and no claim of a working backend.

## Executive decision

A true four-flavour exact-total-ℒ backend is feasible, but it is **not** a small edit of the paper code. The reusable core is the one-flavour antisymmetric-orbit machinery, Wigner algebra, reduced one-body tensors, and the paper's validate-by-projection discipline. The missing product is a four-tower, half-filled Hamiltonian engine with:

1. a complete four-tower coupled basis;
2. reduced actions for all six density pairs and the two symplectic-pair towers, including cross-pair transfer;
3. one global fermion ordering tied exactly to FuzzifiED;
4. compact resolution of the internal `C=P*Ry` and flavour-Weyl sectors; and
5. an exact-ℒ representation of `C2_Sp` (or an equivalent certified irrep projector) for SO(5) labels and copies.

The N=9 dimension benefit is real **if the discrete symmetries are retained**. For the production vacuum block, the exact `L=0` dimension is 14,238 rather than 942,277, a 66.18x vector-dimension reduction. Exact `L` without the `C/D8` projection is much weaker: the additive-charge-only `q00,L=0` dimension is 213,944, and `q00,L=2` is 1,024,604, actually larger than the already discrete-resolved 942,277 m-scheme block. Therefore a charge-only J-scheme is an honest backend milestone but is not yet the N=9 production architecture.

## Source boundary and authoritative model

The current builder fixes four flavours and half filling, `Ne=2N`, in `dqcp_k_projection.jl:6-8,20-27,151-186`. It defines

```text
q1 = n1 - n3,       q2 = n2 - n4,
Omega[3,1] = Omega[4,2] = 1,
H = U0*GetDenIntTerms(N,4,[1]) + V0*GetPairIntTerms(N,4,[1],Omega).
```

The actual construction is at `dqcp_k_projection.jl:206-249`; the six commonly used m-scheme blocks are made from `Ne`, `Lz`, the two Cartan charges, particle-hole/flavour operations, and `Ry(pi)`, then `L2` and `C2_Sp` are applied after diagonalization.

The installed FuzzifiED 1.3.0 source is decisive here:

- `.../FuzzifiED/TI4R3/src/models/opterms.jl:17-40` defines the pseudopotential kernel. With `[1.0]`, the only pair angular momentum is `J=2j=N-1` (relative pseudopotential `l=0`).
- `opterms.jl:61-94` builds the normal-ordered density term in the exact operator order `c†1 c†2 c3 c4`.
- `opterms.jl:138-171` builds the normal-ordered pair term in the same order and uses `mat_b=mat_a'`.
- `opterms.jl:315-354` gives the microscopic `Sp` Casimir, which contains flavour-changing bilinear products and is not supplied by exact spatial angular momentum alone.

No one-body contraction shift should be imported from the paper's O(2) literal-bilinear convention: both DQCP helpers above already return normal-ordered quartic terms.

## Term-by-term Hamiltonian audit

Let

\[
A^\dagger_{fg;JM}=\sum_{m_1m_2}
\langle jm_1,jm_2|JM\rangle
c^\dagger_{m_1f}c^\dagger_{m_2g},\qquad f<g,
\]

with the written operator order and its adjoint fixed before any recoupling. For `[1.0]`, `J=N-1`. The symmetric orbital channel is Pauli-forbidden for two identical flavours. Direct expansion of the FuzzifiED flavour matrices therefore gives

\[
H_{\rm den}=2U_0\sum_{f<g}\sum_M A^\dagger_{fg;JM}A_{fg;JM},
\]

and, because the triangular `Omega` has only `(3,1)` and `(4,2)`,

\[
H_{\rm pair}=V_0\sum_M
\bigl(A^\dagger_{13;JM}+A^\dagger_{24;JM}\bigr)
\bigl(A_{13;JM}+A_{24;JM}\bigr),
\]

up to the common orientation convention used to replace the package's ordered `(3,1),(4,2)` pairs by `(1,3),(2,4)`. The common minus sign cancels in the product. This identity must nevertheless be projected from the actual `Terms` coefficient tensor and residual-checked at every development N; it must not be accepted from the displayed algebra alone.

This separates the required actions:

| Piece | Occupancy action | Reduced implementation | Main missing risk |
|---|---|---|---|
| Six diagonal pair projectors from `H_den` | preserves every `n_f` | either pair-channel projectors, or Pandya `T_f^lambda . T_g^lambda` | four-tree recoupling for non-adjacent tower pairs and the overall factor 2 |
| `A13† A13`, `A24† A24` from `H_pair` | preserves every `n_f` | pair reduced matrix element inside a symplectic cluster | ordered-pair normalization against triangular `Omega` |
| `A13† A24` | `n1,n3 += 1`, `n2,n4 -= 1` | rank-J cluster pair creation dotted with cluster pair annihilation | global Jordan-Wigner phase and outer recoupling |
| `A24† A13` | adjoint change | algebraic adjoint of the preceding task | Hermiticity if generated independently |

The pair term preserves `Ne,q1,q2` but not the four individual occupancies. A backend that enumerates fixed `(n1,n2,n3,n4)` blocks but omits edges between them is physically wrong.

## What can be reused from FuzzySphereLDiag

The following code is reusable after extracting it from the model-specific `Sector` types:

- Doubled-integer CG/3j, exact-rational 6j, cached 9j: `JScheme.jl:45-181,677-745`.
- Canonical fermion-string action, single-flavour Slater M blocks, and highest-weight kernels: `JScheme.jl:194-323`.
- The Wigner-Eckart convention and single-tower reduced tensors `rme_t`, pair creation/annihilation, and single-particle creation/annihilation: `JScheme.jl:325-530,745-762`.
- Numerically projected Pandya/channel weights with asserted coefficient-tensor residuals: `JScheme.jl:551-675` and `O2Scheme.jl:61-269`.
- The verified scalar-product 6j coefficient and explicit-CG reference: `JScheme.jl:653-725`.
- Factorized task/matvec structure and the practice of explicitly adding an adjoint transfer task: `JScheme.jl:842-1048` and `O2Scheme.jl:366-668`.
- Validation patterns: exact dimension identities, dense versus threaded matvec, Hermiticity, internal brute force, and union of exact-L spectra: `JScheme.jl:1504-1633`, `O2Scheme.jl:952-1288`.

The following are not reusable as backends:

- `JScheme.Sector` assumes two towers with total particle number `N` and a Z2 occupancy parity.
- `O2Sector` assumes three towers with `n0=N-n+-n-`, charge `Q=n+-n-`, and the fixed chain `[(J+ J-)Jc,J0]L` (`O2Scheme.jl:16-20,271-364`).
- Its transfer term moves two particles out of one tower into two others. DQCP transfer moves a pair between two **two-tower clusters**.
- `rme_create1` is cached through sentinel keys in the pair-RME dictionary and is documented as observable-only. It needs a typed cache and Hamiltonian-level normalization tests before reuse.
- The O(2) charge-conjugation signed permutation only swaps two charged towers. DQCP particle-hole dualizes all four towers and must also be reconciled with spatial `Ry`.
- Model-specific O(2) contraction shifts and channel weights do not belong to the already normal-ordered DQCP Hamiltonian.

## Exact-L basis that is actually required

For each flavour tower use the paper's orthonormal decomposition

\[
\wedge^{n_f}V_j=\bigoplus_{J_f,\alpha_f}
V_{J_f}\otimes \mathbb C^{m(n_f,J_f)}.
\]

A balanced tree aligned with the symplectic pairs is preferable:

\[
\left|\left[(n_1J_1\alpha_1,n_3J_3\alpha_3)J_{13},
(n_2J_2\alpha_2,n_4J_4\alpha_4)J_{24}\right]L\right\rangle .
\]

Enumerate all `0<=n_f<=N` satisfying

\[
\sum_fn_f=2N,\qquad n_1-n_3=q_1,\qquad n_2-n_4=q_2,
\]

all tower multiplets, both cluster triangles, and the final `J13,J24 -> L` triangle. The exact charge-only dimension is

\[
d_L(q_1,q_2)=\sum_{\rm allowed\ paths}\prod_{f=1}^4m(n_f,J_f).
\]

This basis is complete and includes all occupancy blocks coupled by `H_pair`. A sequential four-tower chain is also correct, but makes the symplectic transfer less local.

Only three new angular objects are necessary if the balanced tree is used; a general 12j implementation is not required:

1. **cluster one-body tensor RME**: a single-tower rank-lambda RME folded with a spectator tower by a 9j;
2. **cluster distinct-flavour pair RME**: two rank-j creation/annihilation RMEs coupled to `J`, again a 9j and dimension factors;
3. **outer scalar product**: two cluster tensors of the same rank coupled to a scalar at fixed `L`, using the already verified `scalar_coef` 6j.

Thus a cross-cluster density action is two cluster 9j factors times the outer 6j. The `13 <-> 24` pair transfer has the same structure with rank `J=N-1`. What is missing is not a named Wigner 12j; it is a tested four-tower composition of these objects, multiplicity matrices, and fermion grading.

## Fermion and phase contract

This must be frozen before implementation:

1. The authoritative mode order is FuzzifiED's orbital-major order `o=(m-1)*4+f` (`opterms.jl:61-92,138-169`).
2. A written monomial is applied rightmost first; each elementary action contributes `(-1)^(occupied lower modes)`, matching `JScheme.apply_ops`.
3. The factorized tower basis must carry an explicit isometry to that global order. If tower-major storage is used, attach the exact inversion parity for reordering occupied modes; never assume an ungraded tensor product.
4. Define ordered symplectic pair creation first as package `(3,1)` and `(4,2)`, then prove any conversion to unordered `(1,3),(2,4)` by the global isometry.
5. Generate the reverse transfer as the algebraic adjoint, not by a separately typed phase formula.
6. Fit/project every channel coefficient from the m-scheme tensor and assert residual `<1e-12` at small N. Then compare full random-vector actions. This follows the paper's sound rule that no hand-derived phase is trusted untested.

The existing `exact_l_oracle.py` is useful but not yet this contract: it uses flavour-major modes (`exact_l_oracle.py:1-14,112-120`) and tests normalized pair primitives, not the authoritative half-filled `GetDenIntTerms+GetPairIntTerms` matrix. Its mode convention must be connected to FuzzifiED by an explicit signed isometry before it can be the final oracle.

## Discrete and SO(5) sector mapping

Spatial `Ry(pi)` is not an independent reduced-space label. In an integer-L multiplet its action on the `M=0` representative is

\[
R_y(\pi)|L,0\rangle=(-1)^L|L,0\rangle.
\]

FuzzifiED's particle-hole `P` and `Ry` each reverse M. Their product

\[
C=P R_y
\]

preserves M and is the rotation-scalar involution to implement in a reduced exact-L space. The exact relation to the current labels is `c=p*(-1)^L`.

At `q00`, the flavour operations `X1`, `X2`, and `X` generate `D8`: `X` interchanges `X1` and `X2`. The current labels comprise four one-dimensional irreps `(X1,X2,X)=(s,s,t)` and one row of the two-dimensional irrep `(1,-1,0)`. At `q11`, only the exchange `X` remains inside the charge sector. These actions must be represented compactly on the four-tower basis. Merely projecting the initial Lanczos vector while allocating the whole charge-only basis loses much of the memory benefit.

Exact L still does not determine an SO(5) irrep. Current state selection uses, among others, `C2=0` (singlet), `2` (vector), `5` (symmetric tensor), and `3` (adjoint/current), as seen in `dqcp_k_projection.jl:735-749`. The first backend may apply a reduced `C2_Sp` inside exact-L energy-degenerate subspaces; a later backend may use explicit Sp(4) irreps. In either case, degenerate **projectors/subspaces**, not arbitrary eigenvector columns, are the unit of validation. Exact L also does not resolve repeated SO(5) copies or `K†K` primaries.

## N=9 exact dimension census and the 213,944 versus 14,238 distinction

For any rotation-scalar internal group element `g`, the trace on angular-momentum multiplicity space is exactly

\[
t_L(g)=\operatorname{Tr}_{M=L}(g)-\operatorname{Tr}_{M=L+1}(g).
\]

For `q00`, character projection gives

\[
d_{L,c,\rho}=\frac{1}{16}\sum_{\epsilon=0}^1\sum_{g\in D_8}
c^\epsilon\chi_\rho(g)^*\,t_L(C^\epsilon g).
\]

For the two-dimensional `D8` irrep this formula is its multiplicity, i.e. the dimension of the single `(1,-1,0)` row used by the current Basis, not the two-row isotypic dimension. For `q11`, replace `D8` by `{1,X}` and `1/16` by `1/4`.

The existing exact census already computes the required signed Fock-space traces. Applying the formula above reconstructed **all 20** registered N=9 q00 dimensions in their published order:

```text
942277, 936968, 935708, 931254, 1843841, 1849466, 914561,
912498, 908133, 906899, 935708, 931254, 942277, 936968,
1843841, 1849466, 908133, 906899, 914561, 912498
```

The strict label of 14,238 is

```text
N=9, Ne=18, q1=q2=0, L=0,
C=P*Ry=+1, D8 irrep (X1,X2,X)=(+1,+1,+1).
```

Because `L=0` implies `Ry=+1`, this is exactly the L=0 content of current `q00_P+_W+++_Ry+`. In contrast, 213,944 is `N=9,Ne=18,q1=q2=0,L=0` **before C or D8 projection**. Summing the ten `C x D8-row` dimensions at L=0 gives 213,944. There is no contradiction and the two values must not be used in the same ratio.

Minimal reproduction for 14,238, run from `dqcp_analysis` with Python `-B`, is:

```python
from dqcp_exact_census import *
N = 9
P, X1, X2, X, Ry = dqcp_generators(N)
C = compose(P, Ry)
gens = (C, X1, X2, X)
weights = mode_weights(N)

def trace(mask, two_M):
    T = identity_transform(4*N)
    for bit, g in enumerate(gens):
        if mask & (1 << bit):
            T = compose(g, T)
    target = (2*N, two_M, 0, 0)
    if T.ph:
        return particle_hole_trace(T, weights, target, "character_burnside")
    return number_trace_recursive(T, weights, target)

# C=+, W+++ has character +1 on all 16 elements; L=0 uses M=0 minus M=1.
print(sum(trace(mask, 0) - trace(mask, 2) for mask in range(16)) // 16)
# 14238
```

The production-relevant low-L counts are:

| Current m-scheme block | exact-L content | m dim | J dim | dimension ratio | 72 Float64 columns |
|---|---:|---:|---:|---:|---:|
| `q00_P+_W+++_Ry+` | `L=0,C+,W+++` | 942,277 | 14,238 | 66.18x | 0.5055 -> 0.00764 GiB |
| same | `L=2,C+,W+++` | 942,277 | 65,342 | 14.42x | 0.5055 -> 0.03505 GiB |
| `q00_P+_W+++_Ry-` | `L=1,C-,W+++` | 936,968 | 39,946 | 23.46x | 0.5026 -> 0.02143 GiB |
| `q11_P-_X-_Ry+` (phi source) | `L=0,C-,X-` | 3,038,103 | 45,642 | 66.56x | 1.630 -> 0.02448 GiB |
| `q11_P+_X+_Ry+` (tensor source) | `L=0,C+,X+` | 3,029,630 | 44,572 | 67.97x | 1.625 -> 0.02391 GiB |
| `q11_P-_X-_Ry-` (phi target) | `L=1,C+,X-` | 3,032,359 | 131,722 | 23.02x | 1.627 -> 0.07066 GiB |
| `q11_P+_X+_Ry-` (tensor/current target) | `L=1,C-,X+` | 3,032,359 | 131,722 | 23.02x | 1.627 -> 0.07066 GiB |

The q00 m dimensions are independently registered in `dqcp_exact_census_reference_v1.json`. The q11 values above are derived by the same exact character calculation; their eight sectors sum to the independently counted additive `q11,M=0` dimension 24,221,144, but no stored FuzzifiED q11 reference table was found. The memory column counts raw state entries only; it excludes channel tables, task graphs, Krylov workspace, C2, observables, and temporary contractions. It is not a timing prediction.

## Smallest honest oracle and implementation gates

The current small oracle passed 12 unit tests for anticommutation, pair normalization/Pauli zeros, transfer adjoints, scalar commutation with `L+`, highest-weight orthonormality, and an independent `L2` spectral projection. Those are good primitive tests, but its `N=3, Ne=2` pair examples are not a half-filled DQCP Hamiltonian oracle.

The smallest honest **full-model acceptance oracle** should be `N=4, Ne=8`, not a two-particle pair test. It should explicitly enumerate the global FuzzifiED-ordered Fock basis, build `Hden` and `Hpair` separately from authoritative `Terms`, form exact-L highest-weight isometries, and compare every small block. `N=2,3` remain useful sign/normalization smoke tests. `N=6` is the first required regression size. `N=8` is required before N=9 because single-tower angular multiplicities first exceed one there (`wedge^4 V_{7/2}` contains multiplicity-two J sectors), so smaller N cannot validate all alpha-index contractions.

Required gates, in order:

1. **Basis completeness:** tower identity `sum_J (2J+1)m(n,J)=binomial(N,n)`; four-tree count equals `D(M=L)-D(M=L+1)`; discrete exact-L sums reconstruct every registered m-scheme block.
2. **Antisymmetry/phases:** canonical anticommutators; normalized allowed pair states and zero forbidden same-flavour channels; explicit signed tower-to-global isometry; every occupancy-changing transfer compared to the global Fock oracle.
3. **Hermiticity:** `Hden=Hden'`, `Hpair=Hpair'`; transfer reverse equals the exact adjoint; random complex probes even if the production Hamiltonian is real.
4. **Rotation:** small-N full-space `[H,L2]` and `[H,L+]` relative norms `<1e-12`; no matrix elements between different L; the reduced matrix is independent of which M component is used to construct it.
5. **Particle/flavour/SO(5):** exact preservation of `Ne,q1,q2`; certified `C,D8/X` characters; projected `C2_Sp` spectra and degenerate projectors agree with FuzzifiED.
6. **Small-N equality:** for N=4 all eigenvalues of `Hden`, `Hpair`, and their physical combination agree blockwise to about `1e-11`; random matvec relative error `<1e-12`. Repeat representative blocks at N=6 and multiplicity-stress blocks at N=8.
7. **Rectangular operators:** for every required observable, compare `U_dst' * O_m * U_src` with the reduced action, including source/target direction, phases, singular values, and subspace-invariant matrix-element norms.

When bases inside a degenerate multiplicity space differ by an orthogonal/unitary rotation, raw matrix entries and solver columns are not invariant. Compare the known isometry, full operator action, spectra, principal angles, projectors, and singular values as appropriate.

## Honest N=9 capability boundary

What is established now:

- exact charge-only and exact discrete-resolved N=9 multiplicities are computable without materializing a basis;
- the character construction reproduces all 20 registered q00 m-scheme dimensions;
- low-L production blocks plausibly reduce Lanczos-vector storage by 14-68x;
- the pair primitives and highest-weight construction have small, passing unit tests.

What is not established:

- no four-tower reduced Hamiltonian equals `GetDenIntTerms+GetPairIntTerms` yet;
- no N=9 four-tower basis/task graph has been built or timed;
- no discrete-symmetry compact basis, reduced `C2_Sp`, SO(5) copy resolution, `K†K`, or projected-OPE path exists;
- channel/task count and cold-start table construction may erode the vector-memory gain;
- no N=9 wall-time or peak-memory speedup can be quoted.

The go/no-go sequence is therefore: full N=4 oracle -> N=6 regression -> N=8 multiplicity and cold-start benchmark -> N=9 `L=0,1,2` benchmark. Only after a complete eigensolve, including build and validation, may the dimension ratios be translated into a performance claim. Until then this work is a **validated census plus primitive oracle, not a backend**.

## Status delta

**COMPLETED:** Audited the paper's two-/three-tower implementation, the installed FuzzifiED operator source, and the current SO(5) builder; derived the four-tower basis and minimal recoupling set; extended the N=9 census conceptually to exact L plus production discrete labels; specified the oracle and validation gates.

**EVIDENCE:** Exact character projection reconstructed all 20 registered N=9 q00 dimensions; `q00_P+_W+++_Ry+,L=0` is 14,238. The existing primitive-oracle suite passed 12/12 tests locally.

**NEW_CONCLUSIONS:** The required spatial recoupling can be built from cluster 9j objects plus the existing outer 6j; no standalone 12j engine is necessary. The production memory benefit requires `C/D8/X` compaction, not exact L alone. `C=P*Ry`, with `c=p*(-1)^L`, is the correct reduced-space particle-hole label.

**CHANGED_ASSUMPTIONS:** The earlier statement that a like-for-like discrete exact-L ratio was unavailable is no longer true at the census level: fixed-L character traces provide it and reproduce the reference table. It remains unavailable at the Hamiltonian/timing level.

**UNRESOLVED:** Full four-tower Hamiltonian action, globally pinned pair-transfer phases, compact internal-symmetry basis, reduced `C2_Sp`, SO(5) copies, rectangular observables, and N=8/N=9 performance.

**NEXT_ACTION:** Implement only the N=4 global-Fock full-H oracle and a four-tree channel enumerator first; do not optimize or submit N=9 jobs until componentwise matrix equality passes.

**VALIDATION_RUN:** `python -B -m unittest -v` in `exact_l_oracle`: 12 tests, all PASS. A read-only character calculation using `dqcp_exact_census.py` reproduced the 20-entry N=9 reference dimension list and produced the table above.

**CONFIDENCE:** High for representation counts, model decomposition, and the capability boundary; medium-high for the proposed factorized implementation until its phases are measured against the full FuzzifiED oracle.

**FILES_CHANGED:** `optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_feasibility/FEASIBILITY.md` only.

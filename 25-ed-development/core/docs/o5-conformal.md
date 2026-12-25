# N4 O(5) physical Lambda and small-K projection

Run `experiments/o5_conformal.jl` with the root Julia project. The example solves
the complete 78-dimensional `00p` and 64-dimensional `00m` spectra once and
reuses them for three local generator candidates, fitting, strict lowering,
K², and projection followed by H re-diagonalization. The implementation is
`models/O5Vector/src/conformal.jl`; no old program is loaded at runtime.
The experiment saves `results/o5_conformal.toml`, with separate `raw` and
`diagnostic_fit` sections and an explicit `fit_accepted=false`.

The validated result is the **calibrated raw Hamiltonian-density generator**.
N4 cannot support an accepted three-candidate improved-generator fit: its full
`L=1,C2=0` sector contains only one state, so the independent third-descendant
vacuum-annihilation constraint is unavailable. A low fit residual does not
remove that physical limitation. The returned `fit_accepted` is therefore false.

## Physical convention and selection

The candidates, in density/gradient/field order, are the `l=1,m=0` components of

```math
n^\dagger n,\qquad
\tfrac12\sum_a\left[v_a^\dagger\nabla^2v_a+
(\nabla^2v_a)^\dagger v_a\right],\qquad n_6.
```

The gradient local density must be symmetrized before taking `l=1`; Hermiticity
of its spatial integral alone would not establish this. All components use
`R²=N`, matching the Hamiltonian slice. The raw combination is `[1,-U1,h1]`.

Within degenerate energy clusters, `resolve_quantum_numbers` rotates the solved
vectors using L2/C2, without running another Hamiltonian solve. The vacuum and S
are the first two `L=0,C2=0` states; the lowest `L=2,C2=0` state is the stress
anchor. Define `α=3/(E_T−E_0)` and `ΔS=α(E_S−E_0)`. The descendant anchor is the
`L=1,C2=0` state nearest `ΔS+1`. The raw Lambda is multiplied by a complex scale
so its S-to-descendant matrix element is the positive real `sqrt(2ΔS)`, exactly
as in the donor `normalize_generator_terms` function. Its overall phase does
not affect K². This calibrates a microscopic generator; it is not an OPE result.

The improved fit attempts vacuum-null constraints in the first- and third-
descendant channels and the same S normalization. Rows are phase-fixed before
calling the common complex-preserving real-coefficient fit. At N4 the density
column is numerically null in those constraints. The new function reports its
column norm and excludes that unidentifiable column before fitting the remaining
two; the original column rescaling can instead generate a coefficient of order
`10^14` from roundoff. This diagnostic fit is not used to claim improvement.

The legacy lowering definition retained here is

```math
(K_z)_{ij}=\Lambda_{ij}\,\mathbf1[E_i<E_j-10^{-10}],\qquad
K^2=3K_z^\dagger K_z.
```

It is the donor's frequency split, with no extra energy-difference factor. The
factor three is valid only after the source has been restricted to rotational
scalars (`L=0`) and target to `L=1` at the same C2. It is not a weight for general
L. Both source and target spectra are complete in this example; there are five
scalar singlets and one spin-one singlet. Full target coverage removes missing-
target window error, but does not remove finite-size or microscopic-operator
error. `singlet_conformal` refuses incomplete input spectra for this bounded
workflow rather than inferring completeness from small eigenpair residuals.

## Executed N4 result

At `U1=0.197`, `h1=-0.0985`:

- `α=14.2455507483103`, `ΔS=1.51780041699208`.
- The only spin-one singlet has scaled energy `2.41307977637057`.
- The raw calibrated generator's vacuum leakage norm squared is
  `0.117955359051458`; calibration does not make it annihilate the vacuum.
- Raw K² eigenvalues are `[0,0,0,0,2.14538751885536]` up to roundoff.
- Threshold `0.25` retains four scalar combinations. After diagonalizing H
  inside that retained space, excitation energies are
  `[0,0.106545576496725,0.262833098736081,0.412364985437697]`.
- The last two projected states have normalized H residuals about `0.03727`
  and `0.02945`. These are projection errors, not failed ED convergence;
  the retained subspace is not H-invariant. Four small-K modes are not evidence
  of four identified CFT primaries.

The experiment contains numerical regression assertions for the actual raw
K² spectrum and projected energies, as well as normalization, orthogonality,
factor-three construction and the unavailable-fit status.

It additionally solves the complete 42-dimensional `10p` vector block once and
uses the lowest `L=0,C2=2` state as phi. One vector `l=0` insertion is shared by
the unprojected and raw-K-projected calculations of
`|<phi|O|S>/<phi|O|vac>|`. The Cartesian component-1 normalization cancels and
gives the same ratio as the donor's weight-raising operator. Both estimators are
`0.245221567713726`. Here the vacuum and lowest S already survive the raw-K
projection, so their unchanged ratio demonstrates reuse and consistency rather
than improvement. This is a finite-N microscopic-normalized estimator, not an
extrapolated CFT OPE coefficient.

## Function-level oracle and provenance

The source is `7e0a637`,
`dqcp_reproduction/o5_run/o5_fitzpatrick_generator.jl` in the old O5 integration
worktree. Selected functions were evaluated only in an isolated temporary oracle:
`o5_local_observables`, `generator_candidates`, `raw_generator_terms`,
`normalize_generator_terms`, and `scalar_k_projection`. Their support functions
were extracted individually as needed. No old file was copied wholesale, and
normal experiments/tests contain no donor path.

| New function | Mathematical source |
|---|---|
| `generator_candidates` | `o5_local_observables` and `generator_candidates`; same symmetrized densities, explicit normalization |
| `_phase_row` and fit inside `singlet_conformal` | `phase_fixed_real_row`, `fit_generator_terms`; complex equations retained and null-column diagnosis added |
| raw calibration | `normalize_generator_terms` |
| anchor selection | `pick`, `pick_nearest_scaled_dimension`, stress-scale part of `compute_size` |
| lowering/K²/projection | `scalar_k_projection`; now calls common core functions |
| `resolve_quantum_numbers` | New local joint-label extraction from already solved degenerate subspaces |
| `singlet_ope_ratio` | Same ratio as donor `singlet_ope_ratio`, with the preassembled insertion and states supplied explicitly |

Using the same physical N4 source/target states, the old and new candidate
matrices differed by `4.25e-18`, `0`, `0` in Frobenius norm. The calibrated raw
lowering matrices agreed to `4.09e-16`; K² spectra to `3e-15`; the low-K source
projectors to `3.27e-16`; and H re-diagonalized excitation energies to `6e-17`.
The compared old and new scalar spaces both had dimension five. This directly
checks the physical operator normalization, transition direction, lowering mask,
component weight and projection, independently of comparing arbitrary eigenvector
phases. It does not validate an improved fit absent the missing third anchor.
The original `raising_vector_terms_local` and `singlet_ope_ratio` functions were
also evaluated independently. Both the unprojected and projected ratios agreed
with the new component-1 implementation to `2e-16`.

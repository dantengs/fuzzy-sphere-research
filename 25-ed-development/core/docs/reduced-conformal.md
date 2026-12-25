# Reduced bases and conformal contractions

The core accepts affine Hamiltonian actions and complex state matrices. No model
name, flavour count, K² threshold or rotational multiplicity is selected here.

`reduced_basis(family, snapshots)` uses twice-reorthogonalized snapshot columns.
It caches every `Hq*Q` and `Q†HqQ`; `reduced_states(rb, theta; nev)` diagonalizes
only the reduced Hamiltonian. Its StateSet carries normalized residuals and
`info.absolute_residuals`. The latter use `Σq cq HqQ y - E Qy` directly, avoiding
subtraction of residual Gram matrices. This requires full-space vectors during
queries: query memory/work is O(n r nev), not independent of full dimension.
`greedy_basis` chooses candidate points with the largest absolute residual.
Independent full solves on holdouts remain necessary: a small residual alone
does not prove a reduced model contains the lowest branch or all degeneracies.

`reduce_operator(O, target_rb, source_rb)` returns the rectangular matrix
`Qtarget† O Qsource`. For solved states use the shared
`matrix_elements(O, source_states, target_states)` function. Complex conjugation
and target-row/source-column ordering are retained throughout.

`fit_coefficients(A,b; weights, real_coefficients=true)` fits real physical
coefficients using both real and imaginary constraints and a column-scaled SVD.
It reports rank and residual rather than silently treating an underdetermined
fit as a unique physical determination. The caller supplies independent fit
constraints and validation channels.

`lowering_matrix` removes entries whose target energy is not strictly lower.
`k2_operator(components; weights)` sums explicit nonnegative `wq Kq†Kq`, allowing
different target dimensions but requiring a common source space. The model must
supply every physical component/sector and its normalization; there is no
automatic `3 Kz†Kz` rule. `project_small_k(H,K2; threshold)` keeps all modes below
the supplied threshold, then re-diagonalizes H in the retained subspace. It
reports the K² separation and residuals within the supplied source space.
Missing target sectors and incomplete energy windows require separate physics
checks, and are not certified by these residuals.

`align_subspace` compares equal-rank orthonormal spaces via singular overlaps.
`track_subspaces` takes explicitly paired energy/quantum-number clusters and
aligns each with SVD. For near-degenerate clusters it returns the rotated energy
matrix, not a falsely diagonal energy list. Many-body bases must be the same,
or the caller must first apply an explicitly defined physical embedding.

Function-level provenance:

| New functions | Donor and mathematical reuse |
|---|---|
| `_snapshot_basis`, `reduced_basis`, `reduced_states` | DQCP `optimization/rbm_exact_l_j_scheme_n9_20260913/rbm/RBMCore.jl`: `append_orthonormal_block`, `build_reduced_model`, `ritz`, `direct_residuals`; generalized real two-term implementation to complex arbitrary affine terms and direct stable residuals |
| `align_subspace` | Same donor `principal_subspace_fidelity`; extends singular-overlap diagnostics with Procrustes rotation |
| `fit_coefficients` | O5 `.kk-exactl-integration-worktree/dqcp_reproduction/lib/ExactLKKCore/src/generator_fit.jl`: `scaled_real_constraint_solve`; retains column scaling/SVD, stacks complex equations rather than discarding phase information |
| `lowering_matrix`, `k2_operator`, `project_small_k` | Same O5 core `small_k.jl`: `energy_lowering_mask`, `lowering_matrix`, `k2_operator`, `small_k_subspace`, `projected_energies`; explicit multi-component weights and stable projected residuals replace model gates and variance subtraction |
| `greedy_basis`, `reduce_operator`, `track_subspaces` | New small compositions of those mathematical operations |

No complete donor file, model adapter, launch contract or publication gate was
copied. `test/reduced_conformal.jl` exercises complex RB holdouts, direct residual
agreement, rectangular contractions, phase-invariant real coefficient fits,
K² energy re-diagonalization and rotated degenerate subspace tracking.

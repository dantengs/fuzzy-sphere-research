# LockedLanczos isolated repair candidate, 2026-10-02

This is a local correctness candidate against FuzzifiED/KrylovKit.jl commit `677d6100e00b50e6d3621a5e15970d82dc6d8924`. Only the copied `KrylovKit.jl/src/eigsolve/lockedlanczos.jl` is changed. The public checkout and production environments remain unchanged. Parent evidence `../git_refs_check.json` and `../raw_file_check.json` records the upstream check; this package is not an upstream release, deployment, or PR.

## Changes and numerical contract

1. After a complete Lanczos recurrence and after restart, project the residual twice against the locked basis, then update its stored norm. The next normalized vector therefore remains in the locked orthogonal complement. The active tridiagonal recurrence and its small-memory hard-locking design remain in place.
2. Lock at most `K-1` of the current `K` Ritz vectors. This leaves a valid active column and removes the `D[K+1]` access in the all-active-converged branch.
3. Check original-operator residuals before locking and before accepting a proposed convergence stop. The projected residual must satisfy the existing `tol_lock` rule; its original-operator residual must satisfy the requested `tol`. Applying `tol_lock` to the original residual as well can stall because finite-accuracy previous locks contribute residual components omitted by the projected problem.
4. Refresh candidate eigenvalues using the original Rayleigh quotient, and recompute every returned Rayleigh value and residual using `A`. Sort the joint locked/active result by the requested selector. `ConvergenceInfo.converged` counts the returned residual norms at or below `tol`; `numops` includes every certification application of `A`.
5. Distinguish the requested residual tolerance from numerical breakdown. A retained Ritz vector with `beta < tol` does not imply that the unexplored complement is exhausted. The breakdown threshold uses `eps * maximum(abs, D)`; an exactly zero residual also stops. No random restart or dense full eigensolve is added.

The correction preserves the projected Hermitian factorization up to rounding; it does not claim exact arithmetic equality after floating-point projection. `test_invariants.jl` checks the actual relation `(I-U*U')*A*V = V*T + r*e_k'`, not only final eigenpair residuals.

## Measured original-operator comparison

All entries use dimension 64, request 24 states, active dimension 12, `tol=1e-10`, default `tol_lock=tol/1000`, one BLAS thread, and the same start seed. `comparison_baseline.toml` and `comparison_repaired.toml` contain exact counts and source paths.

| Case/version | Maximum actual residual | Orthogonality Frobenius error | Energy error | A applications | Restarts/iterations |
|---|---:|---:|---:|---:|---:|
| diag(1:64), upstream | 5.475 | 3.505 | 23.0 | 291 | 59 |
| diag(1:64), candidate | 3.509e-11 | 1.306e-14 | 3.553e-15 | 309 | 52 |
| rotated same spectrum, upstream | 8.296 | 3.730 | 24.0 | 304 | 61 |
| rotated same spectrum, candidate | 2.437e-11 | 1.394e-14 | 6.373e-14 | 310 | 52 |
| diag(1:64)-1000I, upstream | 8.849e-12 | 2.070e-14 | 1.705e-12 | 283 | 56 |
| diag(1:64)-1000I, candidate | 7.838e-12 | 1.319e-14 | 1.137e-13 | 286 | 47 |

The upstream positive cases falsely report convergence with reported residuals around 1e-11. The candidate reports original-A residuals and independent counted calls equal `numops`. Counts are not a speedup claim: certification costs extra applications, orthogonalization cost is not summarized by matvec count, and timing logs include JIT.

## Validation

All five executable test suites passed: 321 assertions total. The final broad suite was rerun after source freeze, and the candidate SHA-256 is `7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad`.

- `test_repair.jl`: 28 cases / 215 assertions. Positive/negative/positive-shift diagonal, orthogonally rotated, and complex Hermitian matrices; selectors `:SR`, `:LR`, `:LM`; k greater than active dimension; a 16-level close cluster with sufficiently large retained space; full-space and over-requested boundaries; deterministic 4x4 bounds witness; loose locking; maxiter exit.
- `test_invariants.jl`: 21 assertions. Active dimension never exceeds 12; up to 23 locked states. Maximum locked-active overlap is 4.54e-14, maximum normalized-residual locked overlap 1.82e-16. Maximum projected-factorization defect is 1.23e-11 for the +1000 shifted complex case, versus operator norm over 8000; the unshifted diagonal defect is 1.96e-13.
- `test_precision.jl`: 16 cases / 64 assertions across Float32, ComplexF32, Float64, ComplexF64 and CGS2, MGS2, CGSIR, MGSIR. Uses precision-scaled tolerance `eps^(2/3)`, not an unattainable 1e-10 for Float32.
- `test_ising.jl`: three matrix-free public Ising Hamiltonians / 15 assertions. Original public generator parameters U0=4.75, U1=1, h=3.16, exact L and both Ising parities, no particle-hole projection. Independent dense eigenvalues are used only in tests.
- `test_limits.jl`: 6 assertions. The deliberately narrow clustered run ends at 2000 iterations with zero converged states and an actual residual maximum 7.909; the initial exact eigenvector returns one of three requested states. Both outcomes are honestly reported instead of being accepted as complete solutions.

| Ising sector | Dimension | Requested/active | Max original H residual | Orthogonality | Energy error | A applications |
|---|---:|---:|---:|---:|---:|---:|
| N=8, L=0 | 36 | 24/12 | 3.858e-12 | 1.012e-13 | 1.422e-14 | 206 |
| N=10, L=0 | 148 | 24/12 | 7.495e-11 | 2.099e-14 | 2.132e-14 | 321 |
| N=10, L=1 | 316 | 24/12 | 4.087e-11 | 3.232e-14 | 1.510e-13 | 356 |

The bounds witness returns four orthogonal approximate pairs with actual residuals at most 0.4243, legitimately below the intentionally loose 0.5 tolerance, instead of indexing outside D. This test checks API correctness, not precision suitable for physics.

## Limits and status

The method remains a scalar restarted Lanczos method. A starting vector in a proper invariant subspace cannot discover missing directions. A retained subspace narrower than a tightly packed cluster can stall; `test_limits.jl` explicitly verifies honest nonconvergence for the narrow 16-level cluster (m=24 retains initially 14 vectors), while m=32 succeeds. Small residuals alone cannot establish completeness of a degenerate eigenspace. This patch does not implement block starts, automatic reseeding, cluster-aware retention, or production-sized memory/performance certification.

The candidate still depends on a Hermitian operator and a reliable reorthogonalizer; no claim is made for no-reorthogonalization configurations. Independent review should inspect these boundaries and the stopping/count conventions before adoption. No production deployment is requested or performed here.

Reproduce all checks with `run_tests.ps1`. Runtime is the existing Julia 1.11.7 executable; the isolated `env/Manifest.toml` points only its KrylovKit dependency to this copy. Cached dependencies are reused, and the public package remains unmodified. `lockedlanczos.patch` is the single-source-file diff; `provenance.json` records source hashes.

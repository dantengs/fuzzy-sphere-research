# Independent review of the isolated LockedLanczos repair

2026-10-02. **Conditional acceptance of the local repair candidate; no default-path blocking defect found.** This is not approval for production deployment or a claim that all supported numerical configurations are reliable.

The original defect specification was read from `../../lockedlanczos_audit_20261001/REVIEW.md`. The candidate was reviewed against the pristine source, not against the implementer's assertion count. I wrote and ran five additional reviewer programs, containing **69 numerical cases**, with Julia 1.11.7, one Julia/BLAS thread, `--compiled-modules=no`, and `--check-bounds=yes`. The code and result receipts are the `reviewer_*.jl` and `reviewer_*_results.toml` files beside this report; the first broad receipt is named `reviewer_results.toml`.

Source identities throughout this review:

- Candidate `KrylovKit.jl/src/eigsolve/lockedlanczos.jl`: SHA-256 `7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad`.
- Pristine `../../paper_2609_35960_readonly_20260930/public_KrylovKit/src/eigsolve/lockedlanczos.jl`: SHA-256 `4c5f34c97ef7c94f85487f3f3cbdd4a35bcda3af849419704acb31feebecbce7`.

Only reviewer-owned files were written. No implementation, public checkout, frozen package or production environment was changed.

## What the code now gets right

**Locked complement and Lanczos relation.** The important change is the timing of `project_locked_residual!` at line 18: it acts after the complete recurrence and after restart, then updates the stored last beta. Thus the vector normalized by the next expansion is the corrected residual. Updating beta and residual together avoids retaining the old normalization coefficient after projection. In exact arithmetic, the old residual is already orthogonal to the locked space; the additional projection is a rounding correction, not a new exact identity for an arbitrary corrupted factorization. The corrected relation is therefore appropriately understood with a finite-precision perturbation.

I independently instrumented the iteration and reconstructed `(I-UU')AV - VT - r e_k'`, as well as active/locked orthogonality and the normalized residual's locked overlap. Two complex Hermitian cases used 40 requested states, active dimension 10, and up to 39 locked states; one deliberately used `tol_lock=tol=1e-5`, and the other selected alternating positive/negative spectral ends with `:LM` at `tol=1e-10`.

| Maximum metric | Loose lock | Alternating ends |
|---|---:|---:|
| Projected relation defect | 2.064e-13 | 3.706e-12 |
| Locked-active overlap | 4.182e-15 | 5.748e-14 |
| Active orthogonality error | 9.144e-15 | 9.307e-14 |
| Locked orthogonality error | 1.529e-14 | 9.111e-14 |
| Normalized residual's locked overlap | 2.358e-16 | 2.370e-16 |

The spectral norms are 64 and 32, respectively. These results support maintenance of the relation to rounding accuracy in the tested settings; they are not a proof for every floating-point input.

**Original-operator residual and convergence count.** The pre-lock check, prospective stop check, and final checks apply the original `A`, not just its deflated action. Returned Rayleigh values and residual vectors are recomputed, jointly sorted, and `info.converged` counts the returned norms meeting `tol`. This closes the original mechanism for accepting a tiny projected residual with a large discarded locked component. The count describes individual returned residuals, not a guarantee that all returned vectors are orthonormal, that a requested multiplicity has been found, or that the first `info.converged` entries form a converged prefix. Consumers should inspect `info.normres` when accepting a partial result.

The normal-scale independent cases agree with this residual-count contract. In deliberately unstable single-pass orthogonalization cases, the final certificate correctly reported only 3–4 converged states out of 40 requested, rather than claiming completion despite large original residuals.

**All-active-lock boundary.** At line 155, `nl <= K-1`, together with `keep <= K-nl`, makes every access `D[nl+j]` valid for `j<=keep`. If `nl=0`, `keep<=K-1` ensures room to expand. If `nl>0`, `keep<=K-nl<K` likewise ensures progress. The original deterministic 4-by-4 witness with `krylovdim=2`, `tol=tol_lock=0.5` now finishes under checked bounds, returning four vectors with residuals between 0.361 and 0.425. No out-of-bounds access occurred. The comment saying keep is *strictly* smaller than `krylovdim-nl` is stronger than the actual necessary inequality, but the code's non-strict bound is safe.

**Complex arithmetic and arbitrary sorting.** The active tridiagonal problem remains real for a Hermitian operator while the basis and overlaps can be complex. I tested Float64, ComplexF64, Float32, and ComplexF32 full/over-requested problems, with precision-appropriate tolerances. A complex 48-dimensional problem with `EigSorter(x -> abs(x-2.2); rev=false)`, 18 requested values, and active dimension 10 returned 19 converged values in the correct custom order; maximum original residual was 6.057e-11 and spectral error 1.066e-14. This is additional evidence beyond the implementer's `:SR/:LR/:LM` tests.

## Acceptance limits and actionable recommendations

1. **Single-pass CGS/MGS remain unsafe for reliable eigenvector sets.** With a rotated 64-dimensional spectrum, 40 requested states and active dimension 8, default MGSIR and MGS2 passed all 12 real/complex stress cases: orthogonality error at most 1.94e-14 and residuals below 1e-8. The corresponding 12 single-pass CGS/MGS cases reached errors of 4.3–5.24 in orthogonality and 11–15 in original residual norm. The final count refused completion, so this is not a reproduced false-success regression. Nevertheless, the API accepts these options without a specific guard and performs no final joint-orthogonality check. Recommend explicitly documenting or rejecting non-reorthogonalizing options for this repaired algorithm, and retaining an independent orthogonality gate before any future production use.

2. **The residual certificate is a floating-point diagnostic, not a rigorous error bound near the arithmetic floor.** For `A=[1e10 1; 1 1e10]`, start `[1,0]`, and `tol=1e-10`, the returned vectors/values have zero residual when evaluated in BigFloat, but the implementation's fused residual calculation reports 3.885e-7 and 1.515e-7 and counts zero converged states. At shift 1e14, ordinary separately rounded `A*v-lambda*v` can itself report zero even for a BigFloat residual of 0.015625. Thus comparing two Float64 residual expressions without a scale-dependent allowance is misleading. These observations do not invalidate the normal-scale repair; they restrict the meaning of a certificate when `tol` approaches or falls below `eps*norm(A)`. Do not describe the check as an interval/rigorous bound or promise arbitrary absolute tolerance after huge shifts.

3. **The breakdown test is scale dependent and may return an incomplete spectrum honestly.** Line 122 uses `eps*maximum(abs,D)`. For `[s 1e-11; 1e-11 s]`, requesting two states with `tol=1e-10` returns two at `s=0` and `s=1`, but only one at `s=1e6`; the latter has residual 1e-11 and `info.converged=1`. This is a numerically unresolved invariant-subspace decision, not evidence of a complete spectrum. Likewise scalar Krylov iteration cannot be expected to recover all exact multiplicities from one initial direction. My degenerate and rank-deficient probes returned honest partial sets with orthogonality retained, including 17 of 32 requested states for a matrix with 16 distinct positive eigenvalues and a 16-dimensional nullspace. A caller needing multiplicities must use a block method or explicit complementary starting vectors and check the requested count.

These limitations should remain visible in any subsequent proposal to deploy the repair. Within reorthogonalized, normal-scale real/complex Hermitian use, the repair addresses both documented defects and restores honest original-operator residual reporting in the independent cases examined. No production deployment was performed or authorized by this review.

## Reproduction

Use the existing isolated `env` and the depot specified by the parent task:

```powershell
$env:JULIA_DEPOT_PATH='X:\research\fuzzy sphere计算优化\review\zhou_public_smalltest_20261001\depot;X:\research\fuzzy sphere计算优化\.julia-depot'
& 'X:/research/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe' --startup-file=no --compiled-modules=no --threads=1 --check-bounds=yes --project=review/lockedlanczos_repair_20261002/repair_work/env review/lockedlanczos_repair_20261002/repair_work/reviewer_probes.jl
```

Run the same command with `reviewer_stress.jl`, `reviewer_nullspace.jl`, `reviewer_arithmetic.jl`, and `reviewer_relation.jl` for the other receipts. These are diagnostic probes with numerical receipts, not an assertion-count proof. One reviewer script had a parsing typo in its first exploratory invocation; it was corrected, rerun successfully, and its final results are in `reviewer_stress_results.toml`.

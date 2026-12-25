# VERDICT: pass

Phase 0 passes independent review. Gates 0A, 0B, and 0C meet the decisive contract for the recorded RTX 4070 run. This verdict promotes the Phase 0 result to the claim tier `numerically_validated` only; it is not physical acceptance of the O(5) model or production-scale performance.

## 0A

**Pass.** The evidence records Julia 1.10.12, CUDA.jl 5.11.3, FuzzifiED 1.3.0, KrylovKit 0.10.4, `CUDA.functional() == true`, and a complete `CUDA.versioninfo()` report. The CUDA runtime and compiler are 12.9; driver 616.56 supports CUDA 13.4. Required extension objects `FuzzifiEDCUDAExt`, `FuzzifiEDKrylovKitExt`, and `FuzzifiEDSparseArraysExt` are all present.

The synchronized FP64 `CuArray` check returned `fp64_sum = 32.0`. Scalar indexing was disabled. Pool evidence was captured before allocation, after allocation, and after reclaim: reserved memory changed from 0 to 32 MiB and returned to 0. Exit code was 0, the failures array was empty, and stderr was empty. Total-device telemetry peaked at 3480 MiB, below the 7372.8 MiB (7.2 GiB) limit.

## 0B

**Pass.** The recorded run used the actual upstream FuzzifiED 1.3.0 `GetEigensystemCuda` path at the official `nm = 12`; `reduced_from_official` is false and `official_minimal_diff` is `none`. The audited frozen script fixes `nst = 20`, `krylovdim = 50`, and `tol = 1e-8`, enumerates all eight `(P,Z,R)` sectors, calls `GetEigensystemCuda` directly, disables scalar indexing, synchronizes CUDA, and fails on any non-finite eigenvalue or eigenvector entry.

The eight returned counts were `22, 20, 20, 25, 20, 20, 21, 24`. Each count is at least the requested 20; every recorded eigenvalue count equals the corresponding vector-column count, and the script explicitly rejects non-finite vector entries. Over-return at a complete KrylovKit boundary is accepted by contract. Exit code was 0, the failures array and stderr were empty, and no OOM or scalar-indexing fallback occurred. Total-device telemetry peaked at 3634 MiB, below the 7.2 GiB limit.

## 0C

**Pass.** CPU, GPU, and dense calculations used independently rebuilt Hamiltonians; exact sparse/dense equality is recorded as true. The CPU reference is the safe native FuzzifiED ARPACK wrapper with a `dim x (nev+1)` buffer and `GC.@preserve`; the GPU path calls unmodified upstream `FuzzifiED.GetEigensystemCuda`; the dense reference is FP64 `eigen(Symmetric(Matrix(OpMat)))`.

For `nm = 6`, `nev = 6`, `ncv = 12`, and `tol = 1e-8`, both explicit normalized device `initvec` and upstream default-init modes pass. Across both modes and three GPU repeats, the decisive maxima are:

| Metric | Observed | Limit |
|---|---:|---:|
| GPU residual | `3.781234232103008e-9` | mode-specific `max(10*CPU,1e-8)`; weakest bound `5.399001876273355e-7` |
| GPU orthogonality defect | `1.4481525505533473e-14` | `1e-10` |
| GPU/dense eigenvalue relative error | `2.1490299403154205e-14` | `1e-8` |
| GPU/dense complete-cluster principal sine | `1.4901161193847656e-8` | `1e-6` |
| CPU/GPU complete-cluster principal sine | `3.650024149988857e-8` | `1e-6` |
| Three-repeat eigenvalue spread | `9.059419880941277e-14` | `1e-10` |
| Three-repeat projector sine | `2.1073424255447017e-8` | `1e-7` |

The requested six states form six complete recorded clusters and the cutoff does not cross a cluster. Exit code was 0, the failures array and stderr were empty, and total-device telemetry peaked at 3506 MiB, below the 7.2 GiB limit.

## Decisive evidence

- All three components have exit code 0 and empty failure arrays.
- All nine receipt-referenced stdout, stderr, and telemetry files independently re-hash to their recorded SHA-256 values. All three stderr files are zero length.
- The receipt independently re-hashes to `8C931C7D8DFE398F95A8B2710731F9961F5C284B26AEB2360E3B4DF631D2C56A`.
- Total-device `nvidia-smi` peaks are 3480/3634/3506 MiB for 0A/0B/0C, all below 7372.8 MiB.
- The receipt prohibits unified-memory and host fallback. The audited gate paths use explicit CUDA arrays/upstream CUDA calls, scalar indexing is disabled, and no fallback or OOM is recorded. Copying completed GPU vectors to host for validation is an explicit output-validation step, not a solver fallback.
- The commands consistently use Julia `-g0`. The recorded launcher rationale is compatibility with CUDA 12.9 `ptxas` when non-ASCII path text appears in PTX debug-line metadata; this disables debug metadata, not FP64 arithmetic.

## Gaps classified

### Blocking

None.

### Conditional

None.

### Nonblocking

1. The component and aggregate JSON statuses remain `computed_unvalidated`, with `accepted = false` and `review_required = true`. These are intentional pre-review states rather than failed gates; this independent review is the acceptance artifact and does not mutate raw evidence.
2. Gate 0B JSON does not serialize `tol = 1e-8` or a standalone `finite_vectors = true` field. The receipt pins the script SHA-256, and direct inspection of that frozen script shows the exact tolerance and hard finite-value/vector checks. A future schema should duplicate these decisive fields in the component JSON.
3. Provenance records an unborn Git HEAD and an untracked worktree. The run remains content-addressed by hashes for the plan, environment files, and gate scripts, so this does not block Phase 0 numerical validation; future accepted runs should preferably originate from a committed tree.

## Phase 1 eligibility

Eligible to begin Phase 1. The Phase 0 exit statement is justified for FuzzifiED 1.3.0 `GetEigensystemCuda` on this RTX 4070 and the specified small Ising validation problem. Phase 1 must still independently pass the planned O(5) N=4/N=6 and N=7 complete-subspace gates before any larger-model inference or accepted GPU cache use.

## Claim status

`numerically_validated` for Phase 0 only. Not `physically_accepted`; not validation of O(5) sectors; not approval of N=9/N=10 inference; and not a production performance claim.

## Confidence

High. The verdict rests on frozen machine-readable gate outputs, exact threshold comparisons, direct inspection of the two decisive solver scripts, total-device telemetry, empty error streams, and independently matched content hashes. The listed gaps affect schema/provenance quality, not the Gate 0 result.

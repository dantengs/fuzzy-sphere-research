# Phase 1 O(5) CUDA independent review

**VERDICT: FAIL for the aggregate Phase 1 gate; PASS for the bounded N=4 and N=7 subclaims below.**

The project may retain the successful runs as numerical validation evidence, but it must not claim that the Phase 1 O(5) upstream-CUDA baseline is complete. The plan explicitly requires N=4 and N=6 to pass, plus the N=7 128-to-96 complete-prefix gate. The current N=6 run fails 7 of 14 sector/mode cases. Consequently, these results do not authorize N=9/N=10 inference or promotion of the complete Phase 1 result.

## Evidence reviewed

- Frozen contract: `docs/ai/phase1-o5-contract.json`, SHA-256 `fc1c6e6cda1ce2bb6138eda8c2fc4fae971bdfcd3d3e13826e576e720c241c9d`.
- Committed harness revision: `4481e5bc4c2dad599e113057f3e2877122f20a84`, branch `codex/local-single-gpu-cuda-phase0`, clean at all three runs.
- N=4 component: `results/phase1/20260908T035831003Z/phase1_N4.json`, SHA-256 `E6834200D8E6707C124176903C6FE8E634804BDE77332DF6EC705B02583E6E77`; receipt SHA-256 `810D72595791DE522EEF2339B67BC2C9F0B2496ED1F09F1A0354E627AD204E32`.
- N=6 component: `results/phase1/20260908T035911373Z/phase1_N6.json`, SHA-256 `215326740095BD116A812D082ED822FA4C52D459DD3EEA3AFEF87B65DE995CB3`; failed receipt SHA-256 `3B8DD572AB793E571BC697752E4A1A3F27453D5C236C205B1E7A05205B6A86BA`.
- N=7 component: `results/phase1/20260908T040644723Z/phase1_N7.json`, SHA-256 `4337BA9BA67C30F3C8C5C7876126036BFD98135540F5DCDA484EA005E74B1823`; receipt SHA-256 `A2378E7DF6EF0A974915BBD2793422F9FFD39EAC0DB0833424C56DCE244D0A0B`.
- Independently recomputed stdout, stderr, telemetry, contract, source, lockfile, schema and test hashes agree with the receipts. All five frozen research-source files still match the contract hashes.
- Independent test invocation with Julia 1.10.12 and `--compiled-modules=no`: all reported test sets pass (12 Phase 0 helper tests, Phase 1 contract guards, 5 physical OpMat-refinement tests, and 4 repeated-labelled-block projector tests).

## Validated subclaims

### N=4: pass, limited to operator/matvec equivalence

All seven coarse sectors have the frozen dimensions `78, 64, 42, 42, 23, 15, 36`. Independently rebuilt configuration/basis arrays, Hamiltonian terms and sparse matrices agree exactly, and every basis-column CPU/CUDA FP64 `H*x` relative error is `0.0`, below `1e-12`. Peak total device use is 3666 MiB, below 7.2 GiB.

This validates O(5) Hamiltonian construction and host/CUDA sparse matvec equivalence. It is not a dense eigenspectrum validation: the recorded `denseA` is made from `Matrix(SparseMatrixCSC(dense.hmat))`, so `dense_sparse_equal` is not an algorithmically independent dense diagonalization.

### N=7 `00m`: pass for a complete 95-state prefix, not 96 isolated states

The basis dimension is 39683; CPU and each GPU rebuild agree bitwise and have identical Hamiltonian term/matrix hashes. Both explicit-analytic and upstream-default initialization modes ran three GPU repeats after requesting 128 states. GPU returned 142--143 states. The 96th state belongs to a three-state energy cluster spanning indices 96--98 (diameter about `2.33e-15`), so the harness correctly excludes the entire straddling cluster and validates 95 states.

Across the two modes, worst observed GPU H residual is `1.42e-13`; worst orthogonality defect is `5.33e-11`; worst complete L2/C2-labelled-block principal sine is `8.43e-8`; repeat eigenvalue spread is at most `3.11e-15`; repeat projector sine is at most `4.47e-8`. These satisfy the frozen thresholds. Peak total device use is 4895 MiB. CPU/GPU cache namespaces and backend identities are distinct, and actual returned counts and eigensystem payload hashes are recorded.

The correct statement is therefore “128-state oversolve validated the largest complete cluster prefix below the 96-state comparison boundary, comprising 95 states.” It must not be shortened to “96 states validated.”

## Blocking N=6 result

Only 7 of 14 sector/mode cases pass: both modes of `00m`, `10p`, and `11m`, plus default-init `10m`. Both modes of `00p`, `20p`, and `20m`, and explicit-init `10m`, fail by labelled-projector rank mismatch, refined Gram orthogonality, or CPU/GPU complete-prefix rank disagreement. The aggregate run correctly exits 1 and is marked `failed`. Peak total device use is only 4145 MiB, so the failure is not an OOM or memory-policy event.

The primary root cause is the upstream solver route, with high confidence. FuzzifiED 1.3.0's CUDA extension (SHA-256 `e758deab83a3d161a14a2c4d1905635b5d26e8411f324678c2ddaac11a0483e8`) passes one `CuArray` starting vector to KrylovKit `eigsolve`, discards the returned `ConvergenceInfo`, and returns all Ritz vectors. KrylovKit 0.10.4 explicitly warns that a single-vector Krylov method can theoretically recover at most one eigenvector for a repeated eigenvalue and recommends `BlockLanczos`; it also says callers must check `info.converged`, because nonconvergence is silent at default verbosity. The N=6 failures are exactly missing/unstable repeated-eigenspace symptoms, while pre-solve basis, term, matrix, and memory gates pass.

This attribution is not yet a complete instrumented proof because the upstream wrapper hides `ConvergenceInfo` and failed rows do not retain raw eigensystems or pre-refinement convergence diagnostics.

## Minimum fixes before aggregate acceptance

1. Freeze a new repeated-eigenvalue-safe GPU solver contract: either a block-Lanczos/deflation route with a new backend identity, or a physically justified finer-sector decomposition that removes the unresolved multiplicities. Do not treat larger `ncv`, more restarts, or lucky numerical noise as proof.
2. Preserve and gate the actual KrylovKit `ConvergenceInfo` (or equivalent explicit convergence data), raw returned count, residuals, cluster ranks, and failure-stage diagnostics; rerun all seven N=6 sectors in both initialization modes with three repeats.
3. Record the actual CPU/GPU eigenvalue-error metric and its applied residual limit in each successful report, rather than relying only on fail-closed control flow.
4. If a “dense exact” N=4 claim is desired, perform and record dense diagonalization with spectrum and complete-subspace comparison. Otherwise keep the narrower matvec wording used above.
5. Before publishing reusable caches, include every defined active `grel/cffac` coordinate in the basis fingerprint and persist payloads/markers so payload hashes are independently rehashable. Current payload hashes are useful run diagnostics, not independently replayable cache artifacts.

**Strongest justified status:** N=4 operator/matvec slice and N=7 `00m` 95-state complete prefix are `numerically_validated`; selected N=6 rows are diagnostic passes only; aggregate Phase 1 remains `failed`.

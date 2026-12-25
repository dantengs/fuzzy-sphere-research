# Phase 1 upstream scalar-CUDA diagnosis

Last updated: 2026-09-08

## Decision

The aggregate Phase 1 gate for the unmodified FuzzifiED 1.3.0 CUDA eigensolver is **fail**. The N=4 operator/matvec slice and the bounded N=7 `00m` 128-state oversolve are valid subclaims, but 7 of the 14 N=6 sector/initialization cases fail the complete labelled-eigenspace gates.

| Model slice | Receipt SHA-256 | Result | Peak device use |
|---|---|---|---:|
| N=4, seven sectors | `810D72595791DE522EEF2339B67BC2C9F0B2496ED1F09F1A0354E627AD204E32` | bounded pass | 3666 MiB |
| N=6, seven sectors and two initialization modes | `3B8DD572AB793E571BC697752E4A1A3F27453D5C236C205B1E7A05205B6A86BA` | fail, 7/14 cases failed | 4145 MiB |
| N=7 `00m`, 128-state oversolve | `A2378E7DF6EF0A974915BBD2793422F9FFD39EAC0DB0833424C56DCE244D0A0B` | bounded pass for a complete 95-state prefix | 4895 MiB |

The independent review is stored beside the N=7 receipt and has SHA-256 `A1141CCC1E203727BC805DA7FB6CBE43F44B24593FB619441AED96DD840C4ADE`.

## N=6 failure pattern

Both initialization modes fail in `00p`, `20p`, and `20m`; the explicit mode also fails in `10m`. The observed gate failures include labelled-projector rank mismatch, refined Gram orthogonality failure, and CPU/GPU complete-prefix count disagreement. For example, the N=6 `00p` energy near `0.509688940448` has a repeated labelled block that the scalar-Krylov runs do not span consistently.

The bases and Hamiltonians are independently reconstructed and compared exactly, the N=4 CPU/CUDA matvec checks pass, the successful N=6 sectors coexist with the failures, and all measured device-memory peaks remain below the 7.2 GiB limit. These facts rule out a broad basis, Hamiltonian, matvec, or memory-cap explanation.

## Root cause

The pinned FuzzifiED CUDA extension invokes `KrylovKit.eigsolve` from a single `CuVector` and discards the returned `ConvergenceInfo`. KrylovKit documents that a scalar Krylov factorization cannot reliably recover more than one eigenvector from a repeated eigenvalue; a block factorization is required for complete repeated eigenspaces. This matches the N=6 failure pattern.

Immutable local source identities:

- FuzzifiED CUDA extension: `e758deab83a3d161a14a2c4d1905635b5d26e8411f324678c2ddaac11a0483e8`
- KrylovKit eigsolve dispatch: `1a9c7c5f7878dbb608072507aa939b696c2505281acf43a6f028d61ed5420142`
- KrylovKit block eigensolver: `1b4e034b1d33fe25906e28d853794a31099af0c2218dd732ac22319b42cd6a31`
- KrylovKit block factorization: `221eaac2ade33446befc1e36a76244f42e338ed1cd7fef45f1c846df6935b90c`
- KrylovKit algorithms/defaults: `58fb4eb6f2e53aece9198337f1e87980a7af6e75584d1193500ac45b529f729a`

## Claim boundary

- N=4 is an independently reconstructed operator and FP64 CPU/CUDA matvec result, not an independent dense eigenspectrum validation.
- N=7 validates the complete 95-state prefix. States 96--98 form one boundary cluster and are excluded as a whole.
- Aggregate Phase 1, all-sector N=6 correctness, N=9/N=10 inference, and reusable production eigencaches remain unvalidated.

## Minimum corrective route

Phase 1b will add a project-owned adapter that calls public `KrylovKit.eigsolve` directly on the FuzzifiED-produced `CuSparseMatrixCSC`. It will preserve `ConvergenceInfo`, use a disjoint backend/cache identity, and leave the package depot unchanged. The first gate is the failed N=6 `00p` sector with block sizes 3, 4, and 8: size 3 is a required negative control, and size 4 may be frozen only if size 4 and size 8 agree on the complete CPU/GPU `L^2/C_2`-labelled subspaces and all convergence, residual, orthogonality, boundary, repeatability, memory, and payload-integrity gates pass.

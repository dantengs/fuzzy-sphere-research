# Phase 1b N=6 `00p` BlockLanczos CUDA pilot contract

Status: failed diagnostic v1 contract.  This is a disjoint, project-owned diagnostic
backend, not an invocation of upstream `FuzzifiED.GetEigensystemCuda`.

## Frozen scope

- Scope: ordinary six-flavour O(5), highest-weight `N=6`, sector `00p` only.
- Independently rebuild the CPU and GPU `Confs -> Basis -> Terms -> OpMat`
  inputs.  Require bitwise equality of all active coordinates and equality of
  the assembled sparse Hamiltonian before solving.
- Dimension and matrix nonzeros: `4450` and `199928`.
- Hamiltonian and observable conventions are inherited unchanged from
  `phase1-o5-contract.json`; no result may be extrapolated to another sector
  or to `N=7`/`N=9`/`N=10`.

## Solver identity

`fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1`

The adapter constructs `CUDA.CUSPARSE.CuSparseMatrixCSC` from the independently
rebuilt FuzzifiED `OpMat`, then calls public `KrylovKit.eigsolve` with a
`KrylovKit.Block` of FP64 `CuArray` vectors and `KrylovKit.BlockLanczos`.
The package depot is read-only input.  There is no cache read or write; evidence
is placed only in the new `phase1b/` results namespace.

The pinned public API does not accept an `issymmetric` keyword for the explicit
`BlockLanczos` overload.  Symmetry is instead established by exact CPU sparse
matrix comparison and `A == A'`; choosing `BlockLanczos` is the explicit
symmetric-Hermitian API selection.  Passing a silently ignored keyword is
prohibited.

| parameter | value |
|---|---:|
| solve states | 56 |
| published comparison limit | 48 |
| `which` | `:SR` |
| `tol` | `1e-8` |
| `qr_tol` | `1e-12` |
| `krylovdim` | 112 |
| `maxiter` | 100 |
| orthogonalizer | `ModifiedGramSchmidt2()` |
| eager | false |
| verbosity | 0 |

The initial block is either deterministic analytic host vectors with
deterministic QR/sign canonicalization, or `CUDA.seed!` followed by exactly
`p` FP64 `CUDA.rand` vectors and the same QR/sign canonicalization.  Both raw
and post-QR payload hashes, numerical rank, and minimum singular value are
recorded.  Iterative GPU matvecs use CuSparse and scalar indexing remains
disabled.

## Gates

`ConvergenceInfo` is retained.  It must report at least 56 converged vectors,
with finite residual estimates; returned count must be at least 56.  The raw
and refined payloads are fully hashed.  Each result independently passes
finite-data, H residual (`<= 1e-6`), Gram (`<= 1e-10`), complete-boundary,
and L2/C2 refinement gates. GPU refined H residual must be at most
`max(10*CPU residual, 1e-8)`. CPU/GPU relative eigenvalue error must be
`<= 1e-8` and each complete labelled projector sine must be `<= 1e-6`.

Block size 3 is a mandatory negative control: a pass is an unexpected failure
of the pilot.  The recorded pilot rejected block size 4: it does not agree
with block size 8 across the required complete labelled subspaces.  Block size
8 is a candidate only; no comparison ever uses
individual eigenvector columns inside a repeated labelled block.

The projected plus measured GPU allocation must remain at or below 7.2 GiB.
The launcher records end-to-end and eigensolve-only time separately, and
external `nvidia-smi` samples are required.

This pilot executes one independent CPU/GPU solve per block size and
initialization mode.  It is therefore not a Phase 1b acceptance run: three
independent-process repeatability checks remain a required follow-on blocker
even if every pilot gate succeeds.

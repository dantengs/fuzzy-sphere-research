# ED and FuzzifiED Workflow

Read this reference when implementing or diagnosing exact diagonalization with
FuzzifiED. Do not use it as a substitute for a model contract, state
identification, native-wrapper safety audit, or backend convergence study.

Applies U1, U2, U3, U4 and U8.

## Keep the construction layers explicit

```text
diagonal quantum numbers
  -> Confs
  -> off-diagonal symmetries and selected sector
  -> Basis
  -> simplified second-quantized Terms
  -> Operator
  -> OpMat
  -> eigensystem
  -> H/L2/internal-symmetry residuals and metadata
```

Record physical meaning for every flavour and QN. Verify particle number,
`2Lz`, Cartan charges and discrete eigenvalues directly; a plausible basis
dimension is not a physics check.

Construct reusable terms independently of a basis where the API permits, but
hash the exact assembled operator used by the solve. Keep source and target
bases explicit for rectangular observables:

```julia
op = Operator(source_basis, target_basis, terms; red_q=...)
image = op * Vector(source_state)
matrix_element = target_state' * image
```

Apply the operator first. Native paths may require a concrete contiguous
`Vector`; do not pass an arbitrary view/`SubArray` unless the versioned API
test proves it is supported.

## Solve and classify in phases

For each sector:

1. build the basis and log its dimension;
2. build and solve H with explicit `nev`, effective `ncv`, tolerance and
   native-thread settings;
3. verify finite energies, norms, Gram matrix and absolute H residuals;
4. release H when the next phase does not need it;
5. refine exact degeneracies with projected commuting symmetries;
6. compute L2/internal-symmetry residuals and representation evidence;
7. check the publish boundary against oversolved states;
8. stage payload and validation inputs without declaring scientific success.

Do not keep H, L2, C2, all target operators and every large state matrix live
simultaneously unless a measured memory plan requires it. Prefer one dense
state matrix plus column metadata over repeated `hcat`/reordering copies.

## Thread ownership

FuzzifiED's native/OpenMP work and Julia/BLAS threading are separate. A common
starting point is one Julia/BLAS thread and a measured native thread pool, but
the correct values depend on operator kernels, topology and memory bandwidth.
Prevent nested oversubscription and record:

- allocated logical CPUs and physical cores;
- actual Julia, BLAS and native/OpenMP thread counts;
- affinity/NUMA placement;
- basis dimension, operator nonzeros and per-phase wall time;
- process and cgroup memory peaks.

More native threads can increase full-vector private scratch and serialized
reduction traffic. Benchmark before increasing production concurrency.

## Minimum low-N oracle

Before a scale run or physical claim, use the smallest nontrivial sectors to
test:

- dense diagonalization versus the sparse eigensolver when feasible;
- `[H,L2]` and each declared internal/discrete symmetry;
- repeated random initial vectors through an exact degeneracy;
- rectangular operator direction and adjoint/conjugacy;
- forbidden matrix elements from exact QNs;
- state count, cutoff-boundary and schema failures;
- cold versus cached/seeded invariant low-energy results.

An installation/API smoke test is not a paper reproduction. A precomputed CSV
reader is not a live Hamiltonian regression.

## Performance decomposition

Measure basis/configuration construction, operator assembly, eigensolve,
symmetry refinement, projection/OPE, serialization and replay separately.
Report eigensolver speedup and end-to-end speedup separately. If basis or
operator construction dominates, a better initial vector may be correct but
irrelevant to total runtime.

Parallelize independent sectors, parameter points or source-target pairs only
after their writers and memory lifetimes are disjoint. For cross-sector
operators, stream `X_target' * O * X_source` blocks when possible rather than
retaining every `O*X_source` image.

## Diagnostic boundaries

- A small H residual is not an irrep label.
- A valid eigencache is not a validated point or physical primary table.
- A solver column at a degenerate boundary is not a persistent state identity.
- A completed FuzzifiED call says nothing about cutoff closure.
- A model-specific maximum N must be derived from its encoding and resource
  representation, not copied from another flavour count.

Read [state-identification.md](state-identification.md) before turning
eigenpairs into CFT states, and [fuzzified-safety.md](fuzzified-safety.md)
before touching native buffers, `ncv`, fingerprints or serialization.

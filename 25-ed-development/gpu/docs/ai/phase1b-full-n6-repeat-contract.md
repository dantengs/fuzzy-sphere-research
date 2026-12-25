# Phase 1b full-N=6 p=8 repeat contract

This contract expands the independently accepted N=6 `00p` block-size-8 route to the exact seven ordinary six-flavour O(5) highest-weight sectors. It does not alter or supersede the legacy `phase1b-p8-repeat-contract.json`; the full-N=6 run has its own namespace and binary formats so evidence cannot collide with the accepted `00p` pilot.

## Frozen scope and identities

The parent numerical definition is `phase1-o5-contract.json` at SHA-256 `fc1c6e6cda1ce2bb6138eda8c2fc4fae971bdfcd3d3e13826e576e720c241c9d`. Every child and the aggregate must reconstruct its sector from `Confs -> Basis -> Terms -> OpMat`, verify the frozen basis/configuration/term/matrix hashes below, require exact equality of independently rebuilt active basis coordinates and every sparse-Hamiltonian entry, and require exact sparse symmetry before solving.

| sector | `(q1,q2,parity,ry)` | dim | configs | nnz(H) | limit | solve | krylovdim | structure SHA prefix | full-active SHA prefix | config SHA prefix | H SHA prefix |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|
| `00p` | `(0,0,0,+1)` | 4450 | 8772 | 199928 | 48 | 56 | 112 | `53a446c8` | `31289097` | `cf05ecd5` | `e810d916` |
| `00m` | `(0,0,0,-1)` | 4322 | 8772 | 194828 | 96 | 104 | 208 | `0a364b78` | `2a7df616` | `cf05ecd5` | `7cf16fb1` |
| `10p` | `(1,0,1,+1)` | 3221 | 6442 | 142349 | 48 | 56 | 112 | `ba3b8650` | `02b6bfcb` | `ed009d68` | `92b01c46` |
| `10m` | `(1,0,1,-1)` | 3221 | 6442 | 142349 | 48 | 56 | 112 | `ba3b8650` | `e0a2825a` | `ed009d68` | `28fcbe45` |
| `20p` | `(2,0,0,+1)` | 1658 | 3235 | 61056 | 48 | 56 | 112 | `75918259` | `235c97b5` | `890d4336` | `6ece3103` |
| `20m` | `(2,0,0,-1)` | 1577 | 3235 | 58175 | 48 | 56 | 112 | `bca970bf` | `1c5e4b86` | `890d4336` | `779ad598` |
| `11m` | `(1,1,0,-1)` | 2676 | 5352 | 111244 | 24 | 32 | 64 | `cfa127f2` | `382ef512` | `3c335f93` | `a9ea16d5` |

The complete 64-character digests are normative in the JSON contract. The Hamiltonian-term digest is the same in every sector: `3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871`.

These identities were rechecked without an eigensolve by constructing every sector twice, comparing every active reduced-basis coordinate and every sparse-matrix entry exactly, and hashing both reconstructions. All seven matrices were exactly symmetric.

## Solver and boundary rule

Every child uses public `KrylovKit.eigsolve` with an explicit FP64 block of size 8 and `KrylovKit.BlockLanczos`: `which=:SR`, `tol=1e-8`, `qr_tol=1e-12`, `maxiter=100`, `ModifiedGramSchmidt2`, `eager=false`, and `verbosity=0`. For each sector, `solve = comparison limit + 8` and `krylovdim = 2*solve`; the exact values are frozen in the table and JSON. `ConvergenceInfo` must contain at least `solve` converged states and finite residual estimates, and the returned raw payload must contain at least `solve` states.

The two initialization modes are `analytic` and `default_like`. Each records the seed identity, raw and post-QR hashes, rank, and minimum singular value; each initial block must have rank 8. `default_like` means one CUDA seed followed by exactly eight sequential FP64 `CUDA.rand` vectors and the same host QR/sign canonicalization used by the analytic block.

`complete_prefix` is recomputed independently from persisted CPU and GPU oversolve energies. A sector may produce either `retained-closed-boundary` or `excluded-straddling-cluster`. The latter excludes the entire energy cluster containing the nominal limit and records its extent; it never publishes a partial multiplet. CPU and GPU must agree within a child, and all six children of a sector must have the same cutoff action and the same recomputed published count. The count is therefore an output of the validated boundary calculation, not blindly copied from the coarse limit.

## Exact run and comparison sets

The child set is exactly:

`7 sectors × 2 modes × 3 independent Julia processes = 42 children`.

The 42 `(sector, mode, repeat_index)` identities must be unique and complete, with 42 distinct invocation UUIDs. Every child is launched by a separate `Start-Process` call and binds its PID, start time, and invocation UUID together; because Windows may recycle a PID after a prior sequential child exits, PID value alone is not evidence of process independence. Children run sequentially on one local RTX 4070 and all bind the same CUDA UUID, contract digest, clean Git HEAD, runtime versions, and exact source manifest.

Within each sector, the aggregate compares every unordered pair among the six persisted GPU published payloads: six within-mode repeat pairs plus nine cross-mode pairs. This gives 15 comparisons per sector and exactly `7 × 15 = 105` comparisons. Self-pairs, reversed duplicates, missing/extra pairs, and cross-sector comparisons fail the aggregate.

## Numerical, evidence, and fail-closed gates

Each child retains full `ConvergenceInfo`, raw/refined payload hashes, raw H residual and Gram replay data, L2/C2-refined observables, CPU/GPU complete-prefix data, unordered energy comparison, and complete labelled-projector comparison. Raw H residual is at most `1e-6`; raw and refined Gram operator norms are at most `1e-10`; refined H/L2/C2 residuals are at most `1e-6`; GPU refined H residual is at most `max(10*CPU,1e-8)`. Direct CPU/GPU relative energy error is at most `1e-8`, and the direct complete-labelled-projector sine is at most `1e-6`. Each of the 105 GPU pair comparisons has absolute energy spread at most `1e-10` and complete-labelled-projector sine at most `1e-7`. Individual eigenvector columns inside a repeated labelled block are never compared.

Full-N=6 evidence uses namespace `phase1b/o5-vector-highest-weight-v1/blocklanczos-cusparse-fp64-v1/full-n6-repeats-v1`, published/raw format `O5N6EV1`, and oversolve format `O5N6OS1`. Binary headers bind the sector QNs, all frozen model hashes, contract and parent-contract hashes, role, payload kind, mode/repeat identity, solver dimensions, and recomputed published count. Readers validate fixed magic/version, exact identity digest, size bounds, SHA-256 digests, finite FP64 payloads, exact byte length, and EOF before replay. Julia serialization and reuse as a cache are prohibited.

Every child must pass both projected-memory preflight and external PID-bound `nvidia-smi` telemetry at or below 7.2 GiB (7372.8 MiB). It also records CUDA total/available bytes and an allocator-status digest before and after the solve, Julia process working-set and peak-working-set bytes, and pinned-host allocation bytes (zero unless explicitly used). Unified-memory fallback and host-compute fallback for the GPU solve, scalar CUDA indexing, custom kernels, overlapping children, and multi-GPU execution are prohibited; the independently rebuilt CPU reference solve remains required.

JSON is strict full-input UTF-8 without BOM: duplicate keys, trailing content, nonfinite numbers, unknown/missing keys, and type substitutions fail. Schemas must close every controlled object with `additionalProperties:false`. All artifacts, logs, telemetry, binaries, children, aggregate, exact sets, Git/source/runtime identities, and hashes are rebound in the final receipt. Any incomplete or mismatched evidence forces `failed`; a successful numerical run remains `computed_unvalidated` until independent review.

All receipt and aggregate paths are normalized and resolved beneath the run root. A child must live in the expected direct `<sector>/<mode>-<repeat>` directory and a sector aggregate in the expected direct `<sector>` directory. Path traversal, absolute paths outside the run root, unexpected leaf names, and symlink/reparse-point evidence paths are rejected.

No cache read or write is authorized. Passing this contract can validate only the ordinary O(5) seven-sector N=6 numerical slice. It does not validate aggregate Phase 1 in advance, authorize a production eigencache, extrapolate to N=7/N=9/N=10, or establish a physical conclusion.

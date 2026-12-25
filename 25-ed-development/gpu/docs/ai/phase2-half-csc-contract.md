# Phase 2A/2B resident mixed-index half-CSC CUDA matvec contract

Status: frozen validation input, version 2. This contract authorizes only the
smallest single-GPU FP64 resident half-matrix matvec proof of concept. A passing
machine receipt remains `computed_unvalidated` until an independent review is
written; it is not a production backend or a performance claim.

The machine-readable authority is `phase2-half-csc-contract.json`. The names,
types, thresholds, fixture identifiers, evidence fields, promotion order, and
scope exclusions below must agree with that file.

## Backend interface and identity

The unified selector reserves `cpu`, `upstream_cuda`, `half_csc_cuda`,
`streamed_half_csc_cuda`, and `matrix_free_cuda`. Only the first three are
enabled here. The latter two must fail closed rather than dispatching another
backend.

| selector | backend identity | namespace | role |
|---|---|---|---|
| `cpu` | `julia-sparsearrays-full-csc-cpu-fp64-reference-v1` | `phase2/o5-vector-highest-weight-v1/cpu-full-csc-fp64-v1` | independent full-CSC CPU reference |
| `upstream_cuda` | `cuda-jl-5.11.3-cusparse-full-csc-fp64-reference-v1` | `phase2/o5-vector-highest-weight-v1/upstream-full-csc-cuda-fp64-v1` | preserved small-scale full-CSC CUDA reference |
| `half_csc_cuda` | `project-resident-lower-half-csc-cuda-atomic-fp64-v1` | `phase2/o5-vector-highest-weight-v1/resident-lower-half-csc-cuda-atomic-fp64-v1` | project PoC |

All backend IDs and namespaces are distinct. Cache I/O, implicit substitution,
and cross-backend reuse are prohibited. A requested CUDA backend that is
unavailable or fails must report failure; CPU execution is not a fallback.
Successful `P2-F0` receipts are CPU-only; successful `P2-F1`, `P2-N4`, and
`P2-N6` receipts use `upstream_cuda` or `half_csc_cuda` as the candidate.

## Frozen representation

The PoC represents a real symmetric `n × n` matrix by the lower triangle in
CSC column order:

- `colptr::Vector{UInt64}`, one-based, length `n+1`, first value `1`, last value
  `nnz+1`, and nondecreasing;
- `rowid::Vector{UInt32}`, length `nnz`; rows in column `j` lie in `j:n` and are
  strictly increasing;
- `values::Vector{Float64}`, finite, length `nnz`;
- input and output are `Vector{Float64}`/device equivalents.

Explicit stored zeros are noncanonical and fail. A diagonal is optional and
stored at most once. It contributes `y[j] += a*x[j]` once. A stored entry
`(i,j)` with `i>j` contributes both `y[i] += a*x[j]` and
`y[j] += a*x[i]` once. The `half_csc_cuda` path must not materialize `A+A'`.
Complex values are outside v1 because they require explicit conjugation rules.

Before allocation or conversion, require `n <= typemax(UInt32)` and
`nnz+1 <= typemax(UInt64)`. Every signed or 64-bit row value is checked for
`1 <= row <= n` before explicit `UInt32` conversion. Wraparound, implicit
narrowing, bad pointers, duplicates, upper-triangle entries, and unsorted rows
fail. Small fixtures must match an independent CPU oracle entry by entry.

## Execution and numerical gates

The production-critical route is FP64 throughout. The initial GPU correctness
baseline may use FP64 atomic adds for off-diagonal scatter. This does not create
a bitwise determinism or production-performance claim. CUDA scalar indexing,
unified-memory fallback, host-compute fallback, and cache I/O are prohibited.

For every random or boundary vector, define the relative error denominator as
`max(norm(reference), norm(candidate), 1.0)`. The required gates are:

| gate | limit |
|---|---:|
| `H*x` relative error | `<= 1e-12` |
| bilinear Hermiticity defect | `<= 1e-12` |
| three-repeat relative spread | `<= 1e-12` |
| total externally measured device use | `<= 7372.8 MiB` |

All inputs, outputs, timings, and metrics must be finite. Timing is split into
setup, H2D, kernel, D2H, and total wall time. Performance is descriptive only
until the numerical contract and independent review pass.
Backend preparation measures validation, canonicalization, and matrix upload;
successful receipts require positive measured setup, kernel/compute, and total
times, plus positive H2D and D2H times for CUDA candidates. Literal placeholder
zeroes cannot satisfy a successful receipt.

## Deterministic fixtures and promotion order

Random vectors use recorded SplitMix64 seeds converted deterministically to
FP64 in `[-1,1]`: three vectors, three bilinear pairs, and three repeats per
case. Boundary vectors are zero, ones, alternating sign, first basis, and last
basis, for eight vector cases total. The exact synthetic fixture IDs are
`diagonal-4`, `offdiagonal-2`, `tridiagonal-5`, `empty-columns-6`, and `zero-3`.

1. `P2-F0`: deterministic explicit symmetric fixtures, including empty columns,
   optional diagonals, and off-diagonals. Compare exact canonical half arrays,
   reconstructed full entries, CPU dense, and CPU full CSC.
2. `P2-F1`: on the same fixtures compare CPU full CSC, upstream CUDA full CSC,
   and resident half-CSC CUDA, including backend identity and phase timings.
3. `P2-N4`: run all seven frozen O(5) N=4 sectors with matrix/basis hashes,
   random and boundary vectors, and bilinear tests.
4. `P2-N6`: run all seven frozen O(5) N=6 sectors with the same FP64 gates and
   external PID-bound GPU telemetry.

Each stage is a prerequisite for the next. Passing `P2-N6` makes the resident
PoC eligible for independent review; it does not authorize streamed tiling.

## Required negative fixtures

The implementation must deterministically reject:

- duplicate backend IDs/namespaces and implicit backend substitution;
- dimension or row-index overflow and every implicit narrowing path;
- malformed pointer length/origin/order/terminal, upper-triangle rows,
  duplicates, unsorted rows, zero/out-of-range rows, and nonfinite data;
- double-applied/mirrored diagonal or omitted/doubled off-diagonal semantics;
- Float32 values, input, output, or arithmetic;
- unified-memory or host-compute fallback markers;
- missing or unknown receipt fields, dirty formal Git state, hash mismatch,
  wrong GPU UUID/PID, and failed telemetry.

The diagonal/off-diagonal mutations are expected to fail the numerical oracle;
all structural, identity, precision, fallback, and receipt mutations must be
rejected before a success receipt can be emitted.

## Receipt and provenance

Receipts use `phase2-half-csc-poc-receipt-v1`, allow only
`computed_unvalidated` or `failed`, and reject unknown top-level fields. They
contain validation stage, selector plus an exact backend-ID/namespace tuple,
contract hash, precision and index types, case-keyed matrix identities, environment,
provenance, fixture/vector/bilinear/repeat coverage, prohibited-path execution
attestations, setup/H2D/kernel/D2H/total timings, external memory telemetry,
raw comparison metrics, and failures. `computed_unvalidated` is derived from
the raw `<=1e-12` errors, `<=7372.8 MiB` peak, coverage and prohibited-path
fields; setting a `pass` flag cannot override a failed raw metric. A successful
CUDA receipt also requires functional CUDA and at least one external sample
bound to the target PID. Stage-success coverage is exact: it records all prior
stages, all five synthetic fixtures, eight vector cases, three bilinear pairs,
three repeats, and—for `P2-N4`/`P2-N6`—the seven frozen sector tags. Comparisons
are a JSON object keyed uniquely by `case_id|vector_kind`; stage-specific key
patterns plus exact 40/56 property counts require the complete fixture/sector ×
vector cross-product. Reference and candidate identifiers are also restricted
by the selected backend. Only the
`half_csc_cuda` candidate must attest that no full matrix was materialized;
the two full-CSC references exist precisely to materialize their reference.
The matrix-identity object has the same exact five-fixture or seven-sector key
set as the stage. Every value binds dimension, stored/directed nnz, full-matrix
SHA-256, and half-payload SHA-256; N=4/N=6 values additionally require the
active-basis SHA-256, while synthetic fixtures use `not-applicable`.

Formal evidence additionally requires a clean committed HEAD; source manifest
and hash; contract, project, manifest, stdout, stderr, and artifact SHA-256;
Julia/CUDA.jl/FuzzifiED/KrylovKit/driver/runtime versions; device name, UUID,
and compute capability; PID, invocation UUID, start/end times; exact test
command; and external PID-bound GPU telemetry. A receipt never self-promotes.

## Explicit exclusions

This milestone does not implement streamed tiling, double buffering,
N=7 large-matrix or N=10-like endurance, N=9/N=10 eigensolves,
host-Krylov/GPU-matvec, matrix-free execution, production eigencache I/O,
multi-GPU, or a performance/hardware-purchase conclusion.

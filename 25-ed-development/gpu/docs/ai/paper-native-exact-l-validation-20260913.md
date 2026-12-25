# Paper-native exact-L validation and N=6,7,8 component benchmark

Date: 2026-09-13  
Branch: `codex/exact-l-minimal-o5-pilot`  
Paper: arXiv:2609.11675v1  
Code identity: `FuzzySphereLDiag.jl` commit
`b40b0a8491f1a19e6ded91039a8630893356727b`

## Corrected scope

The previous `ExactLPenaltyPilot` calculation is a full-m-scheme physical
oracle. It selects exact L with `H + mu*L^2` but retains the complete M=0/Ry
vector and sparse operators. It is **not** the native J-scheme introduced by
the paper.

The new minimal O(5) path directly couples six single-flavour highest-weight
towers to fixed total L. It never constructs an M-scheme vector. The first
implemented physical component is the diagonal field term
`-0.0985 n6`. Density and gradient interactions remain unimplemented because
the paper repository ships recoupling kernels only for its two-flavour Ising
and three-flavour O(2) models.

## Validation gates

1. The unmodified paper package completed its full test suite locally:
   Ising `32/32`, O(2) `14/14`, top-level `12/12`, in 97.7 s. This includes
   independent brute force, FuzzifiED anchors, exact multiplet dimensions,
   random matvecs, symmetry, and reference spectra. The fixed source declares
   Julia 1.12; this compatibility run used the project's pinned Julia 1.10.12,
   emitted the expected manifest-version warning, and required no source edit.
2. A direct paper-code smoke test reduced the Ising `(L,z2)=(0,+)` vector from
   60 to 8 at N=6 and from 536 to 22 at N=8; reference-energy errors were
   `3.58e-7` and `8.45e-8` respectively.
3. For six-flavour O(5), the native tower count matches the independent
   FuzzifiED multiplicity oracle exactly at N=4,6,7,8.
4. At N=4, the complete native field-component spectrum agrees level by level
   with a dense old-basis L2 projection to `<1e-12` (`14/14` local tests pass).

## N=6,7,8 dimension and deterministic GPU payload

Both paths use sector `00p`, target `L=0`, FP64, and three live device arrays
(operator diagonal, input, output) for the same `n6` component update.

| N | old M-scheme dim | new native L=0 dim | reduction | old GPU payload | new GPU payload |
|---:|---:|---:|---:|---:|---:|
| 6 | 4,450 | 284 | 15.67x | 0.1019 MiB | 0.00650 MiB |
| 7 | 39,751 | 1,456 | 27.30x | 0.9098 MiB | 0.03333 MiB |
| 8 | 411,905 | 10,442 | 39.45x | 9.4278 MiB | 0.2390 MiB |

The payload reduction equals the vector-dimension reduction exactly. These
numbers are allocation sizes for the three arrays, not estimates of a future
full eigensolver workspace.

## Timing

Each GPU update row is the mean of 5,000 synchronized-after-loop elementwise
field applications. `component compute` includes host construction, GPU
transfer, and the 5,000 updates, but excludes Julia startup and the independent
old-space validation oracle.

| N | old build | native build | build speedup | old/new us per GPU update | component compute old/new | component speedup |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 0.9802 s | 0.4640 s | 2.11x | 14.902 / 12.865 | 1.1475 / 0.6222 s | 1.84x |
| 7 | 3.8379 s | 0.4649 s | 8.26x | 15.209 / 13.847 | 4.0121 / 0.6367 s | 6.30x |
| 8 | 42.5438 s | 0.4606 s | 92.36x | 14.675 / 14.548 | 42.6809 / 0.6427 s | 66.41x |

The isolated GPU update itself is launch-latency dominated and therefore gains
only 1.01-1.16x at these dimensions. The large current gain comes from avoiding
the old configuration/basis construction. This result must not be extrapolated
to the unimplemented density/gradient J-scheme matvec.

The one-off audited runs also executed the independent full M=0/M=1 dimension
oracle. That added 0.66 s, 6.69 s, and 84.47 s for N=6,7,8. Including startup,
telemetry, and this deliberately redundant oracle makes the new audited runs
5.01 s, 10.99 s, and 88.98 s, compared with 4.82 s, 7.63 s, and 46.53 s for
the old component runs. This is validation overhead, not a production cost.

## External VRAM telemetry

| N | old prelaunch -> peak | new prelaunch -> peak | old/new increment |
|---:|---:|---:|---:|
| 6 | 3097 -> 3277 MiB | 3135 -> 3307 MiB | 180 / 172 MiB |
| 7 | 3097 -> 3278 MiB | 3094 -> 3277 MiB | 181 / 183 MiB |
| 8 | 3313 -> 3424 MiB | 3091 -> 3605 MiB | 111 / 514 MiB |

This WDDM device-wide telemetry is not an algorithmic-memory measurement: the
desktop already occupied roughly 3.1-3.3 GiB, per-process memory is reported as
N/A, and the CUDA context/pool is much larger than these small component
payloads. The inconsistent N=8 increment demonstrates the noise. The only
valid memory conclusion from this component test is the exact working-payload
reduction in the first table. A comparable peak-VRAM claim for the full O(5)
solver requires implementing density and gradient recoupling first.

## Decision

The paper's latest exact-L idea is now validated in this project at the basis
and simplest physical-component level. It gives genuine vector compression
that grows from 15.67x at N=6 to 39.45x at N=8 and removes the dominant old
basis-build cost for this component. It is not yet a full Hamiltonian solver;
the next mandatory implementation is six-tower density/gradient RME + 6j
recoupling, followed by low-N full-spectrum and full-solver peak-VRAM gates.

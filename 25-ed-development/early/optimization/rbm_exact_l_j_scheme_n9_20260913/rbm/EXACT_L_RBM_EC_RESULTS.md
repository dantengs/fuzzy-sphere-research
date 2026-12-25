# Direct exact-L RBM/EC regression

Date: 2026-09-14

## Scientific result

`FourTowerRBMAdapter.jl` connects `RBMCore` directly to the FourTower
`Hden`/`Hpair` actions.  The N=6 run uses `FourOperator` plus a dense exact-L
diagonalization as its independent reference.  The N=8 run builds one packed
sector, then reuses its two `PackedFourOperator` components for every snapshot,
query, residual action, and projected matrix.  It never builds a dense
`26452 x 26452` Hamiltonian or an m-scheme `Utree`.

The deterministic regression uses four states, snapshots
`[-0.925, -0.915, -0.905]`, and independent queries `[-0.920, -0.910]`.
All gates passed at both sizes.

| Diagnostic | N=6 | N=8 |
|---|---:|---:|
| exact-L dimension | 556 | 26,452 |
| retained EC rank | 12 | 12 |
| affine-action relative error | 5.15e-16 | 2.43e-15 |
| tuned-spectrum maximum error | 4.09e-14 | 1.24e-14 |
| worst exact-query normalized residual | 3.91e-15 | 7.23e-15 |
| worst EC direct normalized residual | 1.30e-9 | 1.76e-9 |
| maximum query energy error | 1.95e-14 | 5.86e-14 |
| minimum four-state subspace fidelity | 0.9999999999999989 | 1.0 |
| minimum states-3/4 subspace fidelity | 1.0 | 1.0 |
| worst exact/EC orthogonality error | 7.40e-15 | 7.93e-15 |
| residual-certificate discrepancy | 2.64e-11 | 2.22e-10 |

The apparent tiny negative Ritz margins (`-8.88e-15` and `-2.49e-14`) are
roundoff scale and pass the fixed `1e-9` slack.  Both exact and EC spectra keep
the third/fourth-state degeneracy; comparison is made with their principal
subspace, not arbitrary individual eigenvectors.

## Timing and memory

Both local runs used Julia 1.10.12 with one Julia thread and one BLAS thread.
`Sys.maxrss()` is the process-lifetime peak, so the increment from script-start
peak is also retained.  `summarysize` measures retained Julia objects, not the
process high-water mark.

| Measured quantity | N=6 exact-L | N=8 exact-L | N=9 m-scheme v3 job 2189 |
|---|---:|---:|---:|
| Julia threads | 1 | 1 | 8 |
| backend/shared setup wall | 0.404 s | 40.930 s | 288.969 s |
| four-state EC training wall | 1.123 s | 53.339 s | 74.755 s |
| exact snapshot component | 0.803 s | 52.344 s | 48.976 s |
| independent exact query/holdout wall | 0.323 s (2 queries) | 34.327 s (2 queries) | 45.766 s (2 holdouts) |
| warmed reduced online median | 0.000060 s (2 queries) | 0.000515 s (2 queries) | 0.144843 s (9 queries) |
| full runner wall from script entry | 14.779 s | 143.329 s | not recorded |
| process peak RSS | 0.659 GiB | 2.862 GiB | 10.385 GiB |
| retained backend `summarysize` | 0.016 GiB | 0.992 GiB | not reported |

The process RSS values above use binary GiB.  N=6 and N=8 include cold parsing
and compilation in the full-runner wall while the split computational timings
begin at backend construction.  N=9 job 2189 lacked usable GNU-time/Slurm total
accounting, so inventing a total job wall or process CPU time would be wrong.

For resource-accounting context only, the one-thread script-wall products are
0.00411 thread-hours (N=6) and 0.03981 thread-hours (N=8).  The reported N=9
setup plus EC-training wall is 363.724 s, or 0.8083 allocated-thread-hours at
eight threads.  Adding its two exact holdouts gives a reported phase subtotal
of 409.490 s, or 0.9100 allocated-thread-hours.  These are allocation-wall
products, not measured process CPU hours.  The systems, sizes, sector
representations, query counts, cache use, and hardware differ, so no linear
core scaling and no N=8-to-N=9 speedup are inferred.

## N=9 lazy boundary

`build_four_tower_lazy_backend(9)` wraps FourTower's grouped
`BlockLazyOperator` on the 213,944-dimensional charge-only L=0 space without
building packed CSC, dense matrices, a scalar edge graph, or `Utree`.  It is
not the production comparison target.  The old edge-wise `LazyFourOperator`
remains available only through `build_four_tower_edge_lazy_backend(9)` for
tests/diagnostics; the generic callback-level `build_lazy_backend` also
remains available.

The BlockLazy preflight measured about 92.9 s to build, 0.907 s per steady
tuned-point Hamiltonian action, and approximately 643 MB retained
`summarysize`, substantially improving on edge-wise lazy action.  Its
charge-only 120-step reference closes the third/fourth doublet, but that space
is not directly comparable to job 2189.  A partially started charge-only EC
run was therefore stopped without producing an artifact.

`build_four_tower_compact_backend(9)` builds the BlockLazy components once,
constructs the C/D8 orbit isometry, and exposes Hden/Hpair as 14,238-dimensional
C+, W+++ `CompactOperator`s through the same RBMCore contract.
`build_operator_backend` can instead accept already constructed compact
operators.

## N=9 compact C+, W+++ result

The final dual-model run is certified.  It uses snapshots
`[-0.920,-0.9175,-0.9125,-0.910]` and the independent query `-0.915`.
All five snapshot/query eigensolves closed in 80 steps, so no 120-step
fallback was needed.  The query extracts a fifth exact state from the same
Lanczos basis to certify the four-state target boundary.
The external 120-step compact reference energies are
`[12.48294773182338, 14.903393854580436, 17.220290692214462,
18.754347198546654]`; the runner's independent query agrees within `4.27e-14`.
An older, independent FuzzifiED full-spectrum inventory supplies all five query
levels, including the boundary state.  The exact-L query agrees with those five
energies to `4.48e-13` maximum absolute error.  The selected inventory level
keys, one-based CSV lines, source SHA256, per-level differences, and pass gate
are frozen in `independent_reference_check.toml`.

| Compact N=9 diagnostic | Result |
|---|---:|
| physical dimension | 14,238 |
| ground RBM / four-state EC rank | 4 / 16 |
| affine-action relative error | 2.18e-16 |
| worst snapshot exact normalized residual | 1.19e-13 |
| query exact worst normalized residual | 1.34e-13 |
| query EC worst direct normalized residual | 5.43e-13 |
| ground RBM direct normalized residual | 1.62e-13 |
| ground RBM energy error / fidelity | 7.46e-14 / 0.9999999999999967 |
| maximum query energy error | 5.68e-14 |
| full four-state subspace fidelity | 0.9999999999999982 |
| upper two-state subspace fidelity | 0.9999999999999976 |
| residual-certificate discrepancy | 2.08e-10 |
| fifth energy / E5-E4 boundary gap | 18.951591589204178 / 0.197244391 |
| backend build / dual training / exact query | 131.786 / 229.713 / 54.562 s |
| warmed ground-RBM / EC online median | 0.0000285 / 0.000199 s |
| full runner wall / measured process CPU | 450.386 / 443.141 s |
| process peak RSS | 3.267 GiB |
| retained backend `summarysize` | 0.669 GiB |

The first endpoint-only rank-8 attempt is deliberately retained as a negative
control.  Its energy and subspace comparisons passed, but its direct EC
residual was `7.999e-7`, above the unchanged `1e-8` gate.  Adding two symmetric
off-query snapshots reduced that residual by about six orders of magnitude;
the gate was not relaxed.

Because the first attempt did not persist state vectors, both certified EC-only
and final dual-model runs performed fresh calculations.  The negative control,
EC-only closure, and final dual closure together cost `1175.204 s` wall and
`1150.938 s` measured process CPU (`0.31970` CPU-hours).  If endpoint vectors
had already been persisted in a live production workspace, the final run's
measured two inner-snapshot solves plus EC/ground projections and exact
validation query sum to `176.269 s`; omitting the periodic exact validation
query leaves a derived online-deployment increment of `121.706 s`.  Adding the
ground RBM to an already available EC snapshot set costs only the measured
`2.5104 s` projection plus `0.0000285 s` online query.  These are derived
component sums, not the actual elapsed time of this uncached run.

## Same-sector comparison with cluster-example job 2189

Both columns below describe N=9, half filling, and the same C+, W+++ discrete
sector.  Job 2189 uses the 942,277-dimensional FuzzifiED m-scheme block on
eight Julia threads; the exact-L result uses 14,238 states on one Julia/BLAS
thread.  Snapshot counts/state targets and machines still differ.

| Quantity | exact-L compact | job 2189 m-scheme |
|---|---:|---:|
| vector dimension | 14,238 | 942,277 |
| Julia threads | 1 | 8 |
| shared setup wall | 131.786 s | 288.969 s |
| EC training wall | 229.713 s | 74.755 s |
| exact snapshot component | 217.472 s | 48.976 s |
| retained EC rank | 16 | 18 |
| ground RBM rank | 4 | 3 |
| worst certified EC residual | 5.43e-13 | 3.34e-9 |
| ground RBM residual | 1.62e-13 | 1.77e-9 |
| maximum validated energy error | 5.68e-14 | 6.04e-14 |
| minimum reported subspace fidelity | 0.9999999999999976 | 0.9999999999999967 |
| EC online median | 0.000199 s / 1 query | 0.144843 s / 9 queries |
| ground online median | 0.0000285 s / 1 query | 0.019468 s / 9 queries |
| process peak RSS | 3.267 GiB | 10.385 GiB |
| measured total process CPU | 443.141 s | unavailable |

For the shared setup plus dual-training phases, the raw walls are `361.499 s`
exact-L and `363.724 s` job 2189.  Their allocated-thread wall products are
`0.10042` and `0.8083` thread-hours, respectively.  The exact-L full runner's
measured CPU cost is `0.12309` CPU-hours; job 2189 has no usable process-CPU or
Slurm TotalCPU receipt.  These values are reported at their native core counts:
no linear core scaling, inferred eight-core exact-L time, or cross-method
speedup is claimed.

## Artifacts

- `results/exact_l_n6/summary.toml`, `snapshots.csv`, `queries.csv`
- `results/exact_l_n8/summary.toml`, `snapshots.csv`, `queries.csv`
- `results/exact_l_n9_minimal_ec/`: endpoint-only `NOT_CERTIFIED` negative control
- `results/exact_l_n9_compact_ec/`: certified same-sector N=9 result
- `results/exact_l_n9_compact_rbm_ec/`: final dual-model/fifth-boundary result

Each summary records identity (`Ne=2N`, `two_L=0`, `q1=q2=0`), fixed grid,
solver, thread configuration, split wall times, peak RSS, retained object size,
thresholds, diagnostics, artifact field meanings, and every Boolean gate.
The CSVs retain per-state energies, residuals, solver iterations,
orthogonality, Ritz/EC comparisons, and degenerate-pair splittings.
Every one of the five exact-L result directories has a machine-readable
`MANIFEST.toml` plus a verified `SHA256SUMS` companion covering its immutable
numerical outputs, executed runner, adapters, RBM core, and applicable
FourTower backend inputs.  The final directory additionally binds the
independent FuzzifiED inventory and
`independent_reference_check.toml`; the latter verifies the five-state match
without changing the original run summary.

The executed N=9 runner and immutable final summary contain a transposed
literal in the documentary `CD8_STATUS.md` checksum.  This literal was only
written as metadata and was never used by the Hamiltonian or any gate.
`provenance_note.toml` records both strings and their impact, while the final
manifest/checksum list binds the executed runner and the status file's directly
verified SHA256.  No numerical artifact was rewritten.

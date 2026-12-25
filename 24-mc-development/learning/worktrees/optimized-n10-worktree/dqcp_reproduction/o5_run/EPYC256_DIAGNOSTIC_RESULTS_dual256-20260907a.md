# EPYC 9755 N=6/7 128/256-core diagnostic results

Wave: `dual256-20260907a`  
Actual Slurm jobs: `964-980` (`947-963` were test-only estimates)  
Snapshot: `fitz_f7e1013`  
Operations: `fitz_f7e1013_epyc256_c8c8d98d5258f2cf`  
Runtime: Julia 1.11.7, FuzzifiED 1.3.0

This was a single-sample diagnostic wave. Every result remains
`diagnostic_only=true`, `physical_accepted=false`, and
`optimization_approved=false`.

## Solve results

All eight solves completed with exit code zero. The hardware, resource, and
oversolve gates passed 8/8. Each node was measured as two EPYC 9755 sockets,
128 physical cores per socket and two hardware threads per core. The task masks
contained exactly 128 or 256 distinct physical cores as requested.

| N | states | cores | node | wall (s) | eigensolve (s) | average busy cores | RSS peak (MiB) | cgroup peak (MiB) | max H residual |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 6 | 112 | 128 | example-node-384-1 | 29.955 | 1.507 | 1.602 | 655.7 | 861.8 | 3.402e-9 |
| 6 | 112 | 256 | example-node-384-2 | 32.682 | 2.460 | 4.359 | 699.6 | 711.3 | 3.949e-10 |
| 6 | 128 | 128 | example-node-384-3 | 31.169 | 2.259 | 1.739 | 656.9 | 875.0 | 8.586e-13 |
| 6 | 128 | 256 | example-node-384-1 | 33.917 | 3.510 | 4.583 | 690.5 | 715.1 | 1.035e-11 |
| 7 | 112 | 128 | example-node-384-2 | 42.749 | 10.912 | 2.587 | 802.0 | 1162.2 | 7.220e-15 |
| 7 | 112 | 256 | example-node-384-3 | 48.611 | 14.380 | 3.981 | 873.4 | 1145.4 | 6.881e-14 |
| 7 | 128 | 128 | example-node-384-1 | 46.414 | 14.475 | 2.663 | 807.2 | 924.6 | 4.974e-10 |
| 7 | 128 | 256 | example-node-384-2 | 54.368 | 19.253 | 4.222 | 905.2 | 1202.2 | 6.360e-15 |

No solve used swap or recorded an OOM/memory-event increment. The kernel memory
PSI interface was unavailable, so no PSI claim is made. RSS and cgroup peak are
reported separately because they use different accounting scopes. The largest
cgroup peak was 1202.2 MiB (about 3.7% of the 32 GiB allocation).

## 128 to 256 physical cores

| N | states | wall speedup (128/256) | 256-core wall change | eigensolve speedup | busy-core change | allocated-core utilization, 128 -> 256 |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 112 | 0.917x | 9.1% slower | 0.613x | 2.72x | 1.25% -> 1.70% |
| 6 | 128 | 0.919x | 8.8% slower | 0.644x | 2.64x | 1.36% -> 1.79% |
| 7 | 112 | 0.879x | 13.7% slower | 0.759x | 1.54x | 2.02% -> 1.55% |
| 7 | 128 | 0.854x | 17.1% slower | 0.752x | 1.59x | 2.08% -> 1.65% |

The 256-core setting is not retained for N=6/7: it increased system overhead
and made both end-to-end time and the eigensolve slower. Although measured busy
cores increased, only about 1.6-1.8% of the 256 allocated cores were busy on
average. These pairs ran on different but nominally identical nodes and have
one sample each, so they diagnose a clear lack of benefit but are not a formal
repeated scaling study.

## Numerical comparison

All eight strict subspace comparisons failed and the final index remained
`DependencyNeverSatisfied`.

- N=6, 112 states, c128 versus c256: cluster 49 had principal-angle sine
  0.3926 and union rank 5 rather than 3; cluster 52 had sine 0.09388 and rank
  3 rather than 2. Maximum spectrum difference was 3.33e-16.
- N=6, 128 states, c128 versus c256: cluster 49 had sine 0.5542 and rank 5
  rather than 4; cluster 59 had sine 0.02333 and rank 3 rather than 2.
  Maximum spectrum difference was 3.33e-16.
- N=6, 112 versus 128 states: cluster 49 changed dimension from 3 to 4 at
  both c128 and c256.
- N=7, 112 states, c128 versus c256: cluster 46 had sine 0.6141 and union
  rank 5 rather than 3. Maximum spectrum difference was 3.33e-16.
- N=7, 128 states, c128 versus c256: cluster 61 had sine 0.8765 and union
  rank 5 rather than 3. Maximum spectrum difference was 5.55e-16.
- N=7, 112 versus 128 states: cluster 46 changed dimension from 3 to 5 at
  both c128 and c256.

The spectral values agree at machine precision, but the returned bases do not
span identical complete degenerate subspaces. This is consistent with
incomplete/unstable sampling of highly degenerate eigenspaces. The wave contains
no old/new runtime-kernel A/B, and provides no evidence that a Julia kernel
change caused a spectral error or physical spectral drift.

## Decision

- Solve/resource gate: PASS (diagnostic scope).
- Memory gate: PASS for capacity, swap and OOM; PSI unavailable.
- Performance benefit from 256 cores: FAIL.
- Strict subspace reproducibility: FAIL.
- Scaling demonstrated: NO.

For the next N=6/7 diagnostic, use 128 physical cores at most; a smaller core
count may still be preferable. Before any production acceptance, change the
eigensolver strategy to return complete degenerate clusters (for example,
block/subspace iteration or adaptive `nev/ncv` with a fixed initial subspace),
then repeat same-node/socket-swapped runs. Do not solve the present failure by
loosening the principal-angle threshold.

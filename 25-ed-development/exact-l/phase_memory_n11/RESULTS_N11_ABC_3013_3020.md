# N11 `(1,2,L2)` controlled A/B/C execution comparison

**Correction (2026-09-26): Job 3020 C is confounded for performance
attribution.** Its copied package also used `comp_operator.jl` SHA-256
`2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a`,
whereas A/B used production SHA-256
`192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`.
The `src` trees differed in exactly `seg_operator.jl` and
`comp_operator.jl`. C's full Hψ/C2ψ comparisons remain valid numerical
checks, and the observed C timing/RSS values below are preserved. They
cannot isolate the tiled segment builder's performance. A corrected C′
package must retain production `comp_operator.jl` and differ only in
`seg_operator.jl` before a performance conclusion or N12 choice.

Jobs 3013 (A then B) and 3020 (C) ran as fresh Julia 1.11.7 processes
on the same fixed `example-node-384-4` node, each with 64 distinct physical
cores (32 per socket) and one BLAS thread. The existing N11 segment-space
payload SHA-256 was
`1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5`.
All processes used measured `g*=0.9753477137817606`, exact
`(sA,sB,L)=(1,2,2)` dimension `8,488,658`, frozen Hamiltonian and C2
expressions, and identical input-vector SHA-256
`16a868b2c0bb5d8d57f48dbc40b0d61f4aef9b16f1b8a000f1900ff5473b3ee1`.
No eigensolver ran.

A used the original segment builder and original H→C2 order. B used
the original builder, completed the H action, released H objects and
ran full GC before building C2. C used the same phased order with an
isolated copied package whose segment builder tiles temporary
input/product buffers at width 32. The frozen package source-tree
SHA-256 for A/B was
`5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`;
the copied tiled package source-tree SHA-256 was
`8f161689bcca6482b9af367de8a1d6520bf78e851eb778bee338df57e9a8ad67`.
The respective `seg_operator.jl` SHA-256 values were
`a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6`
and `e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36`.

## Full-action physics gate

The streamed comparator rehashed all nine complete Float64 input/action
files and compared every one of the 8,488,658 entries in Hψ and C2ψ.
All comparisons pass the predeclared relative L2 `≤1e-10` and maximum
absolute `≤1e-8` thresholds; the comparator's relative gate was
stricter at `1e-11`.

| Comparison | Hψ max abs | Hψ relative L2 | C2ψ max abs | C2ψ relative L2 |
| --- | ---: | ---: | ---: | ---: |
| B/A | `3.469e-17` | `1.484e-16` | `1.388e-17` | `3.403e-16` |
| C/A | `7.633e-17` | `2.279e-16` | `2.776e-17` | `4.682e-16` |
| C/B | `8.327e-17` | `2.278e-16` | `2.776e-17` | `4.677e-16` |

## Time and memory

| Measurement | A original | B phase-only | C phased+tiled |
| --- | ---: | ---: | ---: |
| H segment build wall (s) | 566.885 | 566.764 | 263.001 |
| C2 segment build wall (s) | 842.675 | 842.668 | 394.666 |
| H+C2 segment build wall (s) | 1409.560 | 1409.431 | 657.667 |
| Harness wall (s) | 1441.563 | 1441.003 | 689.902 |
| GNU elapsed | 24:10.04 | 24:05.96 | 11:36.47 |
| GNU MaxRSS (KiB) | 45,132,308 | 45,579,152 | 22,601,300 |
| Julia VmHWM final (KiB) | 45,132,308 | 45,579,152 | 22,735,736 |
| VmRSS after H segment build (KiB) | 12,177,548 | 12,202,952 | 10,311,848 |
| VmRSS after C2 segment build (KiB) | 19,015,276 | 19,315,404 | 17,693,164 |
| One-shot Hψ wall (s) | 3.979 | 3.811 | 5.864 |
| One-shot C2ψ wall (s) | 1.680 | 1.929 | 3.022 |

B's GNU MaxRSS was 446,844 KiB (436.37 MiB, 0.99%) **higher** than A's;
single-process phasing alone did not reduce peak memory. C's observed
GNU MaxRSS was 50.41% lower than B's, a difference of 21.91 GiB; its
H+C2 build time was 0.4666× B's and harness wall 0.4788× B's. These C
performance differences have a two-file source confound and **do not
establish** a tiled-builder speedup or memory reduction. The physical
action gate passed; the isolated performance gate remains pending C′.

The one-shot actions were slower under C. They include first-use
compilation and are **not** a warmed eigensolver-throughput measurement.
Neither N11 run solved eigenstates. The experiment covers one fixed
`(sA,sB,L)` block and cannot guarantee N12 capacity or full-spectrum
runtime; a bounded N12 preflight is required separately.

Both GNU time processes in Job 3013 and the C process in Job 3020 exited
zero. Compact receipts, per-stage VmRSS/VmHWM and wall logs, comparator
JSON, GNU time reports, and Slurm logs are saved under
`results/n11_ab_3013/` and `results/n11_c_3020/`. Complete vectors
remain under the isolated cluster-example paths
`/nfs/work/researcher/phase_memory_n11_20260926/results/n11_ab_3013/{A,B}`
and `/nfs/work/researcher/phase_memory_n11_20260926/results/n11_c_3020/C`.
The optional B2 two-process protocol was prepared locally but not run.

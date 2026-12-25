# CPU diagnosis and isolated C-prime candidate, 2026-10-05

The first candidate adopts the exact previously developed tiled segment builder, with the frozen composite implementation restored. It is ready for controlled N8/N10 testing; no N8/N10 speedup is asserted here. Only files in this optimizer directory were written. Live packages and N12 jobs were not changed.

## What Job3068 establishes

Whole-process time was 475.539 s, process-tree CPU time 21669.614 s, average busy cores45.568, and allocated-node utilization17.800% of256 physical cores. Peak recorded individual-process RSS was7.360 GiB. Its selected build settings were native1/BLAS32; its ground/current/stress action settings were16/64/32. A256-core denominator does not mean these kernels were intended to occupy256 cores.

`diagnose_3068.py` reproduces the following directly from the fetched stage TSV. The preparation parent and its children must not be added together.

| Recorded stage family | Wall(s) | Average process busy cores | GC(s) | Cumulative allocations(GiB) |
|---|---:|---:|---:|---:|
| Four H/C2 segment builds | 36.513 | 34.665 | 3.711 | 30.106 |
| Three composite spaces | 0.161 | 1.187 | 0 | 0.016 |
| Six composite assemblies | 9.822 | 8.955 | 2.422 | 6.330 |
| Entire prepare_all parent | 210.608 | 54.789 | 6.345 | 36.831 |
| Twelve eigensolver calls | 157.085 | 48.817 | 42.641 | 124.103 |
| H residual validation | 5.233 | 49.867 | 1.921 | 6.144 |
| C2 validation | 7.233 | 44.129 | 2.792 | 8.146 |

Exactly164.112 s of `prepare_all` lies outside its13 visible child stages. The gap contains unmeasured `build_terms`, cache/setup, JIT/specialization and timing boundaries; these receipts do not identify their individual shares. It would be incorrect to attribute all210.608 s to segment construction or to call the entire gap confirmed JIT. The new harness should measure these regions explicitly and separate fresh-process startup from warmed repetitions.

Process CPU includes GC workers, compilation, native runtime activity and possibly idle spinning. Several stage ratios exceed100% of the nominal selected-worker denominator. They cannot be interpreted as useful kernel efficiency. Neither busy spinning nor changing the denominator would be an accepted optimization.

## Source-grounded bottlenecks

The frozen `seg_operator.jl` has serial coupling/part iteration at lines171–178, and serial source/destination sector iteration at lines61–97. `num_th` reaches OpMat generation and sparse action, while BLAS threading is an independent process-level setting. The docstring's "constructs, in parallel" is not an implementation of outer Julia parallelism.

For each allowed sector pair, line82 forms the entire `OpMat*std` product and the entire `stf'*(OpMat*std)` block before extracting only allowed angular-momentum subblocks. The m=0 auxiliary path repeats this pattern. Those temporaries create memory traffic and allocations even for entries subsequently discarded. More threads do not remove that work. The receipts'30.1 GiB cumulative allocation for36.5 s of segment work support an allocation/traffic concern, but do not alone prove bandwidth saturation.

The eigensolver family allocated124.1 GiB with42.6 s in GC. That is a separate optimization opportunity; this one-file builder candidate cannot repair it, and CompOperator is explicitly frozen. Likewise the9.8 s composite assembly and unassigned164.1 s region are outside the segment patch's demonstrated scope.

## Candidate identity and behavior

`FuzzifiED.jl/` was copied from the frozen local package, then its segment file replaced with the exact file fetched from `/nfs/work/researcher/tile_segment_n11_corrected_20260926/FuzzifiED.jl`. `source_audit.json` and `audit_candidate.py` establish:

- Baseline normalized Julia source tree: `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`.
- Candidate normalized Julia source tree: `e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1`.
- Exactly one differing file: `so3lver/core/seg_operator.jl`, baseline`a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6`, candidate`e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36`.
- CompOperator remains`192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`; Project.toml is identical. Harness environments separately pin dependencies.

The candidate adds `_project_seg_tiles!` and carries `tile_width::Int=32` through all relevant BuildSegOperator/BuildSegOperators overloads. It copies at most one tile of source columns, forms that product, and writes directly into the reduced blocks via `mul!`. It skips angular channels without a nonzero normal/fallback factor. The two primary temporary buffers have live size at most `(input_Fock_dimension+output_Fock_dimension)*tile_width*sizeof(T)`, in addition to OpMat, final reduced matrices and implementation-internal workspaces. This is a live-buffer bound, not a whole-process RSS guarantee.

All sector mapping, allowed angular momentum conditions, source m=1 fallback, Clebsch-Gordan normalization, and duplicate-segment alias mapping remain mathematically unchanged. Tiling and the combined fallback divisor can alter rounding, so acceptance is numerical rather than bitwise equality. `BuildTransfSegOperator` is unchanged. The whole one-file difference is saved as `seg_operator_cprime.patch`.

No environment-controlled behavior or outer concurrency was added. The candidate accepts an explicit `tile_width` keyword. The harness must record actual tile width, native worker count, BLAS worker count, affinity, GC thread count and source hashes.

## Local gates completed

`gate_tile_snapshot.jl` is a preserved direct reference comparison. It defines the frozen reference builder under a separate name in memory, checks every populated reduced block and its assignment pattern, exercises the zero-CG auxiliary path, compares complete H/C2 actions, and compares dense reference spectra for the small tested blocks.

- N6, tile width32: H1195 populated blocks/425 fallback blocks, maximum reduced error8.89e-16; C21511 blocks/573 fallback blocks, error1.78e-15. In group(1,2), L0/1/2 dimensions24/82/115, full-action error<=8.89e-16 and maximum spectral error4.98e-14. Passed.
- N4, tile width3: passed, including non-default narrow tiling and auxiliary-path checks. Detailed values are in `gate_n4_tile3.log`.

These are correctness gates under one native and one BLAS worker. They do not establish N8/N10 memory capacity, throughput or KK image agreement. Those are delegated to the paired harness.

## Measurement and follow-on decision

First compare baseline and exact C-prime at identical worker counts, BLAS settings, balanced physical-core affinity, full basis, coupling, complete input vectors, solver settings and H/C2 order. A64-native/BLAS1 pair reproduces the intended isolated historical regime. It must additionally be compared with the actual tuned baseline (native1/BLAS32 for Job3068) before adoption in the current scan. A win over a slower thread configuration is not a scan speedup.

Keep the historical Job3020 speed/memory numbers out of an isolated-builder claim: that C package also changed CompOperator. The new e251... package eliminates that confound. Success requires complete H/C2 vectors, eigenpair residual/subspace checks and KK image checks to pass, then lower measured wall time or memory under a clearly stated equal-work comparison. Report occupancy as a diagnostic alongside those outcomes.

Only if the matched C-prime tests still show a significant serial sector bottleneck should a second, separately hashed candidate add bounded outer jobs. Such a design must preallocate independent output slots, build duplicate aliases only after a barrier, keep inputs read-only, avoid concurrent global BLAS mutations, and bound `outer_workers*max(native_workers,BLAS_workers)` by the allocation. Native OpMat routines and angular-component generation need explicit reentrancy verification; their Julia signatures alone do not establish that. Concurrent full temporaries multiply memory, so measured peak RSS and failure propagation are required. No speculative outer parallel patch has been mixed into the first candidate.

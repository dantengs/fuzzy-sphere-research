# Allocation and solver overhead diagnosis

2026-10-05. This work uses completed Job3068 receipts and a small local N8 profile of the frozen composite operator, followed by a separately authorized isolated composite-operator candidate. It does not modify production packages, change the repaired Lanczos solver, disable GC, reuse returned output buffers, or submit jobs.

## What Job3068 actually measured

Four saved point TOMLs, containing twelve target solves, were read over SSH without loading eigenvector payloads or executing remote calculations. `job3068_points.json` retains their original paths, complete TOML text and SHA-256 hashes. `analyze_receipts.py` verifies each hash and deterministically produces `allocation_accounting.json` and `point_accounting.csv`.

| Block, four solves each | Dimension | H workers | Eigen wall, s | H callback, s | Outside callback, s | H fraction |
|---|---:|---:|---:|---:|---:|---:|
| Ground, (0,0), L0 | 160916 | 16 | 18.943 | 5.708 | 13.235 | 30.13% |
| Current, (0,1), L1 | 748172 | 64 | 57.628 | 39.043 | 18.585 | 67.75% |
| Stress, (0,0), L2 | 773826 | 32 | 81.756 | 62.104 | 19.652 | 75.96% |
| Total | — | — | 158.327 | 106.855 | 51.472 | 67.49% |

There were 1854 H callbacks, averaging 57.635 ms. The callback timer includes output allocation, schedule construction, task dispatch, private scratch, contractions, accumulation, BLAS-policy changes and any GC encountered within the call. It is not a pure arithmetic-kernel timer.

The 51.472 s outside callbacks includes orthogonalization, Ritz/restart work, eigenvector construction and solver control, but also compilation, GC and stage bookkeeping. It cannot honestly be labelled 51.472 s of orthogonalization. In particular, the smaller ground block is dominated by this outside-callback category, whereas the larger blocks are dominated by H action.

The nested stage timer reports 157.085 s, 7668.478 process CPU seconds (48.817 average busy cores), **124.103 GiB cumulative allocations**, and **42.641 s GC**, or 27.15% of stage wall. The 1.241 s difference from outer point timing is preserved rather than hidden. GC overlaps callback/noncallback wall; it must not be added as a third disjoint category. Allocated bytes are not peak RSS.

Segment pair construction's 36.513 s cannot account for all of this. Changing only those four measured construction stages has an accounting ceiling of about 1.083 times whole-process speedup, assuming everything else stays fixed. Higher CPU occupancy alone is not a speedup or an acceptance criterion.

## Evidence that callbacks dominate allocations

The twelve separate H-validation stages provide a useful, explicitly approximate cross-check. They allocate, per returned state, 11.607 MiB for ground, 72.167 MiB for current and 112.820 MiB for stress. The source expression is `norm(H*v - E*v)`: besides H's fresh output, it makes the scaled-vector and difference-vector allocations. Subtracting those two D-vectors and weighting by callback counts estimates **112.880 GiB H-callback allocation**, or **90.96%** of the 124.103 GiB eigensolver total.

This is an inference from repeated validation measurements, not direct N10 callback allocation instrumentation; it retains small container/JIT overhead and scheduling variability. Its agreement with the direct N8 measurement below is useful. Merely allocating a fresh output vector on all 1854 H calls would total only 8.317 GiB. Avoiding that output allocation by returning an aliased shared buffer would be incorrect for Lanczos and would miss most of the observed allocation volume anyway.

## Frozen N8 allocation profile

`profile_n8.jl` used Julia 1.11.7, four Julia threads, BLAS 1, g=0.9437, and the complete N8 (0,0), L0 block of dimension 3298. It verified composite source SHA `192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da` and repaired solver SHA `7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad`. The original profile receipt is `profile_n8_results.toml`.

- A warmed H action allocated about 1.56–1.57 MB, despite its fresh output containing only 26384 bytes. Its four output scratch buffers have a combined lower bound of only 10368 bytes.
- One warmed eight-state LockedLanczos solve made 110 H calls. Total allocations were 188675473 bytes; measured callback allocations were 172355183 bytes, **91.35%**, leaving 16320290 bytes outside callbacks.
- The complete action allocation sample contains 305640 sampled bytes. **292848 bytes, 95.81%, are attributed to the inner loop at `comp_operator.jl:247–248`**: SubArray wrappers, nested Broadcasted objects and boxed Float64 values. Sampling was 2% over ten calls. These are statistical allocation-site measurements, not exact per-site accounting or a proof of one particular compiler-inference root cause.
- The solver profile also sees `basistransform_linear_multithreaded!` at `orthonormal.jl:331`, which allocates fresh retained vectors at restart. That is a real secondary allocation site, but it does not explain the majority of the measured total.

Source inspection also finds rebuilding of incoming-work schedules and active-channel lists on every H action, per-task scratch allocations, and repeated BLAS thread-setting calls. They are legitimate later targets. The measured inner-loop allocation hotspot provides a narrower first intervention than redesigning the solver or introducing shared buffer pools.

The old `arena_alloc.jl`, `gc_o5/allocs.jl` and `round3_dev/prof_alloc_o5.jl` operate on O5Vector/ExactLContext, while `alloc_probe.jl` operates on SO5DQCP compact-space code. Their allocation-profile workflow was useful reference material, but their numerical results and source versions are not evidence about this frozen FuzzifiED composite implementation.

## Isolated candidate and test scope

At the parent's subsequent authorization, `candidate/FuzzifiED.jl` was copied from the frozen baseline. Only `src/so3lver/core/comp_operator.jl` changes. The inner contraction and accumulation now run behind a concrete function boundary; destination/source views are consumed inside the helper, and the output addition uses an explicitly indexed loop. Destination ownership, iteration order, coefficient multiplication, square-root-epsilon angular cutoff, fresh returned vector and task-private buffers are retained. No solver file or segment operator changes.

`candidate/source_identity.json` pins the baseline source tree to `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`, candidate tree to `673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1`, candidate composite file to `93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600`, and unchanged segment file to `a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6`. `create_candidate.py` verifies that no other copied package file differs.

The first exploratory A/B runs built segment coordinates independently. Their eigenvalues agreed, but full H/C images did not: the segment eigenspaces had different arbitrary bases. These runs in `baseline_n8` and `candidate_n8` are **not a passed image gate**. The corrected harness serializes the baseline segment object and requires its exact SHA when loading the candidate run. The accepted comparison must use only `baseline_n8_shared`, `candidate_n8_shared`, and `candidate_n8_gate.json`.

The local gate compares complete H/C images on two identical input vectors, output freshness and preservation of the previous result, eight-state ordinary/Locked spectra, original-H residuals, orthogonality, and the common closed spectral subspace. A separate real/complex synthetic helper test checks the full contraction against a Kronecker product and verifies that the input and output entries outside the owned range remain unchanged. This synthetic check is not a full complex SO5 model validation.

This candidate is separate from the segment-tiling candidate; their effects must not be conflated or combined without a new source fingerprint and separate numerical gates. N10 and broader N8 blocks still require the parent's matched A/B harness.

### Shared-basis local N8 result: passed, limited scope

`compare_n8.py` passed using the exact same serialized segment basis in both processes. The four full-array H/C comparisons have scaled error at most **1.868e-16**. Ordinary/Locked spectrum errors are at most **1.066e-14**; the common seven-state closed-subspace singular-value deviations are at most **2.665e-15**. The in-process original-H residual and orthogonality checks passed, as did output freshness and preservation of the previous returned result. The separate real/complex synthetic helper gate also passed.

| Warm local measurement | Baseline | Comp-only candidate |
|---|---:|---:|
| Median allocation per H action, bytes | 1567878 | 79446 |
| Median wall per H action, ms | 0.9214 | 0.7220 |
| Eigensolve allocation, bytes | 190233184 | 24977780 |
| H-callback allocation within eigensolve, bytes | 173919751 | 8677739 |
| H callback count | 111 | 111 |
| Eigensolve wall, s | 0.2378414 | 0.2121892 |
| Eigensolve GC, s | 0.0121057 | 0 |

The measured allocation reductions are **94.93% per H action** and **86.87% for this eigensolve**. The observed H-action median and one eigensolve are respectively 1.276 and 1.121 times faster. There were 21 warmed actions per variant but only one timed eigensolve per variant; runs were not order-balanced or on exclusively reserved hardware. These timings are useful local observations, not a general speedup claim. The zero GC entry means no GC during that short timed solve, not that the candidate allocates nothing.

The final candidate code was not revised after its first implementation. The necessary test-harness correction was to use a shared saved basis instead of independently generated gauges. Failed first image comparisons remain preserved as evidence, distinct from the passed shared-basis gate.

**Bounded next step:** run the parent's separate, matched N8/N10 composite-only A/B configuration with the pinned tree and full physics gates. Do not combine this with segment tiling until each independent effect is measured. If accepted, the next profiling target is the remaining outside-callback solver work, especially the ground block; retain original-A residual certification and vector ownership. A broad Lanczos rewrite, GC disabling, or returning pooled output buffers is neither justified nor needed by the present evidence.

## Reproduction and artifacts

- `analyze_receipts.py`: read/hash-check copied point TOMLs and aggregate disjoint timing categories and the explicitly labelled validation allocation proxy.
- `profile_n8.jl`: frozen or candidate local profile, with `ALLOC_OUT`, optional `ALLOC_COMP_SHA`, and optional `ALLOC_SEGMENT_FILE`/`ALLOC_SEGMENT_SHA`. Baseline environment is `locked_so5_test_20261002/local_env`; candidate environment is `allocations/candidate/env`. Run baseline first, then use its `segment.jls` and SHA for the candidate.
- `create_candidate.py`: deterministic one-file patch from the original copied baseline and full copied-file difference check. Path sorting deliberately matches Julia's case-sensitive string sorting when hashing the source tree.
- `compare_n8.py`: independent NumPy full-image and closed-subspace gate; writes `candidate_n8_gate.json`.
- `candidate/synthetic_helper_gate.jl`: small real/complex owned-range correctness check.

The Julia invocation used `--startup-file=no --compiled-modules=no --threads=4` for the N8 profiles and the existing isolated local depot. No production package was modified and no cluster job was submitted by this workstream.

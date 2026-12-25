# Ordinary O(5) full-H CPU/GPU old-vs-native exact-L benchmark

Updated: 2026-09-14 (Asia/Shanghai)

## Result

The paper-native exact-L route is correct for the complete ordinary O(5)
Hamiltonian

`H = density - 0.197 * gradient - 0.0985 * field`

in `00p,L=0`.  It reduces both solve time and process-owned CUDA allocation,
with the advantage increasing from N=6 to N=8.  N=9 was completed locally;
neither a cluster CPU nor communication was needed.

The paper source identity used for the implementation is commit
`b40b0a8491f1a19e6ded91039a8630893356727b`.

## Correctness gates

- Gate-B direct-CG native implementation: 184/184 tests pass.
- Recursive 9j assembly: 51/51 tests pass.
- CUDA full-H path: 16/16 tests pass.
- N=4 direct-CG native spectra agree with an independent old-M exact-L oracle
  component by component to at worst `3.11e-15`.
- N=6 recursive D/G/F/H matrices agree entrywise with Gate B to at worst
  `5.7e-15`; every nnz count is identical.
- The lowest eight N=6/7/8 energies agree with the old method at worst
  `3.55e-15`, `4.16e-15`, and `5.77e-15`, respectively.
- Production assembly never constructs the old full M-scheme or L2.

## End-to-end measured comparison

Times use the median when two valid cold-process runs exist, otherwise the
single valid run.  Build includes every physical step before H2D.  Compute
includes build, H2D, GPU eigensolve, D2H, and post-validation.  Cold wall also
includes Julia/package startup and JIT.

| N | dimensions old -> new | nnz old -> new | GPU solve old -> new | total compute old -> new | cold wall old -> new |
|---:|---:|---:|---:|---:|---:|
| 6 | 4,450 -> 284 (15.67x) | 206,820 -> 3,736 | 15.40 -> 6.06 s (2.54x) | 18.20 -> 9.48 s (1.92x) | 31.60 -> 23.84 s (1.33x) |
| 7 | 39,751 -> 1,456 (27.30x) | 3,009,993 -> 91,218 | 22.90 -> 6.37 s (3.60x) | 28.83 -> 10.56 s (2.73x) | 41.54 -> 24.73 s (1.68x) |
| 8 | 411,905 -> 10,442 (39.45x) | 46,944,553 -> 1,671,376 | 46.78 -> 7.42 s (6.31x) | 96.95 -> 20.75 s (4.67x) | 109.61 -> 35.14 s (3.12x) |

## GPU memory

The primary metric is the CUDA stream-ordered pool high-water mark owned by
the Julia process.  WDDM device-wide increments are secondary because they
also include driver/context allocations and unrelated device users.

| N | old pool used high | new pool used high | reduction | old/new reserved high |
|---:|---:|---:|---:|---:|
| 6 | 37.79 MiB | 0.819 MiB | 46.15x / 97.83% | 96 / 32 MiB |
| 7 | 794.79 MiB | 6.038 MiB | 131.64x / 99.24% | 928 / 32 MiB |
| 8 | 5,621.83 MiB | 89.99 MiB | 62.47x / 98.40% | 5,728 / 160 MiB |

At N=6 the coarse WDDM increment is dominated by the fixed CUDA context and
is 192 MiB for the new run versus 148 MiB for the old run.  This does not
contradict the process-pool measurement.  At N=7/8 the corresponding WDDM
increments fall from 1,088/5,888 MiB to 192/320 MiB.

## Pure-CPU old M-scheme versus native exact-L

An independent CPU-only batch used the same physical Hamiltonian and fixed
spectral contract (`00p,L=0`, FP64, `solve_states=16`, publish eight states,
`ncv=80`, `eig_tol=1e-8`).  Each old/new case was run twice in a fresh process
with one Julia and one BLAS thread; the table reports medians.  The formal run
ID is `20260914T040502273Z-full` on branch
`codex/o5-cpu-exactl-benchmark`.

| N | build old / new | eigensolve old / new | post old / new | in-process total old / new | total speedup | cold wall old / new | cold-wall speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 6.932 / 10.689 s | 2.978 / 2.487 s | 1.942 / 1.695 s | 12.096 / 15.050 s | 0.80x | 35.850 / 39.928 s | 0.90x |
| 7 | 9.763 / 11.052 s | 9.601 / 2.507 s | 2.045 / 1.644 s | 21.661 / 15.377 s | 1.41x | 44.945 / 39.384 s | 1.14x |
| 8 | 54.369 / 22.364 s | 231.931 / 2.763 s | 5.038 / 1.784 s | 291.618 / 27.095 s | **10.76x** | 315.401 / 54.119 s | **5.83x** |

The CPU eigensolve alone is faster by 1.20x, 3.83x, and 83.96x at N=6, 7,
and 8.  Thus the CPU-only crossover occurs between N=6 and N=7: exact-L pays
extra construction cost at N=6, but the reduced eigensystem dominates from
N=7 onward.

| N | absolute peak RSS old / new | reduction | incremental peak RSS old / new | reduction |
|---:|---:|---:|---:|---:|
| 6 | 0.565 / 0.602 GiB | 0.94x | 0.108 / 0.147 GiB | 0.73x |
| 7 | 0.771 / 0.690 GiB | 1.12x | 0.318 / 0.236 GiB | 1.35x |
| 8 | 4.342 / 1.614 GiB | **2.69x** | 3.891 / 1.157 GiB | **3.36x** |

At N=8, absolute RSS falls by about 62.8% and incremental peak RSS by about
70.3%.  These RSS values are based on 50 ms working-set sampling, so the exact
factors are approximate.  Worker `Sys.maxrss()` independently gives about a
2.67x N=8 absolute-memory reduction.

The largest old/new difference among the first eight ordered energies is
`3.66e-15`, `4.27e-15`, and `7.22e-15` at N=6, 7, and 8.  All Arnoldi,
physical-H, and old-method L2 residual gates are below `1e-8`.  The independent
review verdict is **conditional pass**: the first-eight energies and the N=8
performance gain are reliable, but the eighth/ninth states are degenerate and
the N=8 sixteen-state cutoff also intersects a higher degenerate cluster.
Therefore this benchmark does not claim equality of a complete eight- or
sixteen-vector invariant subspace; that stronger claim requires oversolving.

## Native exact-L CPU versus GPU

The following combines the CPU-only exact-L medians above with the existing
native exact-L CUDA medians.  For the eigensolve itself, the CPU is faster on
all three tested sizes because the reduced matrices are still too small to
amortize CUDA/Krylov launch and setup overhead.

| N | exact-L solve CPU / GPU | solve winner | in-process total CPU / GPU | measured GPU total advantage | cold wall CPU / GPU | measured GPU wall advantage |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 2.487 / 6.060 s | CPU, 2.44x | 15.050 / 9.483 s | 1.59x | 39.928 / 23.836 s | 1.68x |
| 7 | 2.507 / 6.370 s | CPU, 2.54x | 15.377 / 10.558 s | 1.46x | 39.384 / 24.733 s | 1.59x |
| 8 | 2.763 / 7.416 s | CPU, 2.68x | 27.095 / 20.750 s | 1.31x | 54.119 / 35.135 s | 1.54x |

The total and cold-wall columns are measured cross-run comparisons, not an
isolated CPU-versus-GPU kernel benchmark.  In particular, the CPU batch used
Julia 1.11.7 with `--compiled-modules=no`, while the CUDA batch used the
project's Julia 1.10.12 environment and a different build harness.  The safe
conclusion is therefore: the current GPU eigensolver is not yet faster than
the CPU eigensolver at N=6--8; the shorter measured GPU-run totals come from
the surrounding build/runtime path and must not be attributed to GPU solve.

A follow-up phase profiler resolves that ambiguity.  The CPU broad build
timer contains 8.230, 7.935, and 8.544 seconds outside its basis,
coefficient-projection, and operator timers.  This accounts for 89.4%, 89.6%,
and 77.3% of the apparent CPU/GPU build gap.  A same-CPU Julia 1.10/1.11
control shows both versions pay essentially the same cold-JIT cost; warmed
N=7/8 build time differs by less than 0.3%.  Therefore Julia 1.11 itself is
not the main cause.  Aligning the timer boundary gives derived CPU totals of
6.820, 7.442, and 18.552 seconds, which are 1.39x, 1.42x, and 1.12x faster
than the measured GPU totals.  See
`docs/ai/o5-cpu111-vs-gpu110-phase-attribution.md`.

## Julia 1.10.12 versus 1.11.7 GPU runtime check

Julia 1.11.7 now completes N=6, 7, and 8 after adding a narrow Windows
compilecache transport workaround, dependency-ordered bootstrap, and isolated
pinned environment.  CUDA.jl 5.11.3, KrylovKit 0.10.4, FuzzifiED 1.3.0, CUDA
runtime 12.9, the physical operator, and every solver parameter are unchanged.

The formal batch used two fresh processes per `(N, Julia)` pair and reversed
the runtime order on the second repetition.  Times below are medians in
seconds, shown as Julia 1.10.12 / 1.11.7.

| N | build | GPU eigensolve | total compute | process wall | CUDA used high |
|---:|---:|---:|---:|---:|---:|
| 6 | 2.099 / 2.364 | 8.554 / 13.472 | 13.664 / 19.048 | 33.835 / 41.018 | 0.819 / 0.906 MiB |
| 7 | 3.064 / 3.495 | 9.039 / 14.238 | 14.954 / 20.920 | 33.837 / 40.980 | 6.038 / 6.044 MiB |
| 8 | 14.374 / 14.318 | 9.707 / 15.215 | 26.732 / 33.206 | 45.759 / 54.187 | 90.19 / 80.22 MiB |

For one calculation per fresh process, Julia 1.11 runs at 0.717x, 0.715x,
and 0.805x the Julia 1.10 total-compute speed.  At N=8 it nevertheless uses
11.1% less active CUDA-pool memory and reserves 128 rather than 160 MiB.

A paired N=8 two-pass diagnostic identifies the slowdown as first-call
compilation.  Julia 1.10 eigensolve time changes from 10.183 to 2.670 seconds;
Julia 1.11 changes from 15.354 to 2.288 seconds.  The 1.11 first-call overhead
is 5.552 seconds larger, but its warmed eigensolve is 1.167x faster and its
warmed full calculation is 1.040x faster.  Therefore keep Julia 1.10 for
one-shot jobs, while Julia 1.11 is suitable for a persistent worker or
multi-point scan.

All twelve formal runs pass.  Cross-runtime energy differences are at most
`1.55e-15`, GPU/CPU matvec error at most `3.55e-16`, and the largest residual
is `8.72e-9`.  Full details are in
`docs/ai/o5-julia110-vs-julia111-gpu-benchmark.md`.

Combining the previously accepted Julia 1.11 CPU exact-L medians with the new
Julia 1.11 GPU fresh-process medians gives the following same-runtime-version
context.  The build implementations and cache modes still differ, so the
solver column is the cleanest CPU/GPU comparison.

| N | eigensolve CPU / GPU | CPU solve advantage | total CPU / GPU | CPU total advantage | wall CPU / GPU |
|---:|---:|---:|---:|---:|---:|
| 6 | 2.487 / 13.472 s | 5.42x | 15.050 / 19.048 s | 1.27x | 39.928 / 41.018 s |
| 7 | 2.507 / 14.238 s | 5.68x | 15.377 / 20.920 s | 1.36x | 39.384 / 40.980 s |
| 8 | 2.763 / 15.215 s | 5.51x | 27.095 / 33.206 s | 1.23x | 54.119 / 54.187 s |

For one fresh solve, the CPU remains faster through N=8 because the GPU
solver timer contains first-call compilation.  In the persistent N=8 GPU
profile, the second eigensolve is 2.288 seconds, faster than the measured
2.763-second CPU eigensolve.  This latter comparison is indicative, not a
matched steady-state CPU/GPU benchmark; a persistent CPU session must be
measured before claiming a final warm-throughput GPU speedup.

## N=9 local result and projection of the old method

The new method completed N=9 locally:

- native dimension: 75,622;
- full-H nnz: 74,956,648;
- operator build: 272.93 s;
- H2D / GPU solve / D2H: 0.421 / 8.165 / 0.063 s;
- total compute / cold wall: 287.06 / 301.19 s;
- CPU peak working set: 26.67 GiB out of 61.61 GiB;
- CUDA pool used/reserved high: 1.216 / 1.250 GiB out of 11.994 GiB;
- maximum residual: `2.92e-9`;
- GPU/CPU matvec relative error: `2.95e-16`.

Therefore the local CPU and GPU both support N=9; the proposed cluster-CPU /
local-GPU split was not needed.

The old N=9 method was not run because its conservative lower bound already
exceeds the local GPU.  Extrapolating the last old nnz ratio either as constant
or as a constant change in log-ratio gives 732-785 million nnz.  The CSC
matrix plus 80 FP64 Krylov vectors alone would require 13.50-14.28 GiB, before
CUDA context and solver workspace, versus 11.994 GiB installed.  Scaling the
measured N=8 old total compute by this nnz ratio gives 1,512-1,620 s, so the
measured N=9 new run corresponds to an estimated 5.27-5.64x compute speedup.
This speedup range is an extrapolation, not a measured old-N=9 result.

## Artifacts

- Machine-readable table: `results/end-to-end-comparison/20260914-full-o5/comparison_summary.json`
- CSV table: `results/end-to-end-comparison/20260914-full-o5/comparison_summary.csv`
- CPU and CPU-vs-GPU table:
  `results/end-to-end-comparison/20260914-full-o5/cpu_comparison_summary.csv`
- Julia runtime migration result:
  `results/julia-runtime-comparison/systematic-20260914T142300000Z/systematic_summary.json`
- CPU 1.11 versus GPU 1.10 phase attribution:
  `results/julia-runtime-comparison/20260914-exactl-gpu/cpu111_vs_gpu110_phase_attribution.json`
- Formal CPU source summary:
  `X:/research/O5 vector model fuzzy sphere/dqcp_reproduction/o5_run/cpu_exact_l_comparison_20260914/results/20260914T040502273Z-full/summary.json`
- Valid new runs: `new-fast-n6-run1/2`, `new-fast-n7-run1/2`,
  `new-fast-n8-run1/2`, and `new-fast-n9-run1`.
- Failed plumbing/debug runs `new-n6-run1` through `new-n6-run5` and the
  interrupted unoptimised `new-n7-run1` are excluded from every statistic.

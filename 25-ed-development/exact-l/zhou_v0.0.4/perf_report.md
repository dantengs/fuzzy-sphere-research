# Bounded performance helper, 2026-10-03

`code/performance.jl` implements module `ScanPerformance`. Frozen helper SHA-256: `29acc8dc1757796c3f81ebd85f39836bdee96112158f3de275b05e52609ef6b5`. This helper measures and chooses thread settings; it does not modify the Hamiltonian, Casimir, segment basis, CompOperator implementation, or repaired eigensolver.

## APIs and measurement

- `initialize(out)` records runtime, BLAS, helper hash, Julia pool size, declared exclusive physical cores, and Linux CPU affinity. Set `TUNING_EXCLUSIVE_PHYSICAL_CORES=256` for the exclusive EPYC node; unset means unknown rather than assuming the Julia pool is the physical allocation.
- `stage(f,label)` preserves the result and exception of f while logging wall time, process CPU time, GC time, allocations, and thread settings. It supports Julia do-block syntax and optional `native_threads`/`blas_threads` metadata overrides. Logs are `perf_stages.toml` and flat `perf_stages.tsv`. Completed stages include `busy_cores=CPU_seconds/wall_seconds`, the requested-worker utilization fraction, and a separate exclusive-node utilization fraction. Values are not clipped or inflated. Failed stages preserve the error and available wall/CPU measurements; unavailable allocation/GC fields are not invented.
- `benchmark_build(N,spaces,out)` returns `(native_threads=...,blas_threads=...)`. It takes the largest stored state matrix by element count in each of groups 0 and 1. A genuine scalar density harmonic, l=min(2,N-1), m=0, acts on at most 64 actual source basis columns. Native OpMat action and the full final-basis adjoint contraction are timed separately. OpMat construction itself is profiled once at one native thread and excluded from selection. Production candidates are 1,4,8,16,32,64, bounded by the Julia pool. N<=6 smoke candidates are 1,2,4.
- `benchmark_action(H,C,out,name)` returns the worker count. The controller must set the physical initial coupling before the call. Complete H and C actions use the same deterministic normalized full input vector, with one-thread references. Production candidates are 1,4,8,16,32,64,128,256 within the Julia pool; N<=6 smoke uses 1,2,4. Each action explicitly invokes `*(operator,vector;num_th=n)`.

All settings are warmed before measurement. Two smoke passes or three production passes alternate forward and reverse order. Each measured output is checked against the full one-thread reference with `norm(error)/max(norm(reference),1)<=1e-10`; absolute error norm, reference norm, and scaled error are all saved. Input arrays and H/C coefficient arrays are SHA-256 hashed. The controller separately binds the entire source basis and package hashes.

Build selection minimizes the sum of per-group median times for the respective stage. Action selection uses `0.9*median_H_seconds+0.1*median_C_seconds`; these explicit weights reflect repeated H applications and less frequent C validation. The fewest threads within 5% of the best score are selected. Individual H/C choices and their actual times at the joint selected count are also recorded. This does not claim that every stage is individually fastest.

`TUNING_BENCHMARK=0` disables tuning, with bounded explicit `TUNING_BUILD_NATIVE`, `TUNING_BUILD_BLAS`, and `TUNING_ACTION_THREADS` settings (defaults1). The controller persists its selections in immutable `performance_settings.toml` and skips benchmarks on a normal resume. A partial run interrupted during benchmarking before settings are committed must use a fresh output directory: the helper refuses to overwrite earlier benchmark evidence.

## Local verification

The frozen helper passes `code/perf_unit.jl`: 16 assertions covering stage returns and failures, TOML/TSV consistency, CPU denominator, deterministic array hashes, rejection of invalid outputs, 5% tie-breaking, and the disabled-benchmark return type.

The controller's real N=6 smoke with the final helper passed at initial g=0.9437 and g+0.001; records are in `results/smoke_n6_final`. The earlier `smoke_n6` predates the final TSV logging addition and is preserved as intermediate evidence.

| Local N=6 stage | Selected workers | H median at selection | C median at selection |
|---|---:|---:|---:|
| build OpMat action | 1 | — | — |
| build dense contraction | 4 | — | — |
| ground dimension123 | 4 | 0.228 ms | 0.199 ms |
| current dimension315 | 2 | 1.448 ms | 1.823 ms |
| stress dimension417 | 4 | 1.579 ms | 1.913 ms |

The current block's individual H choice was4 while C chose2; the weighted-within-5% rule selected2. Windows process CPU time is quantized, so many sub-millisecond samples correctly show zero CPU delta; these samples do not establish detailed occupancy. Production Linux uses `CLOCK_PROCESS_CPUTIME_ID`. An average busy-core count is utilization evidence, not a count of pinned or simultaneously active threads at every instant.

## Scope

The 64-column build probe is representative and memory bounded; it is not a proof of full-build optimality, nor a replacement for measured stage totals. Local N=6 timings are functional evidence only and must not determine N=10 EPYC9755 settings. No production benchmark or speedup is claimed here. The historical 64-versus256 observation motivates a sweep, but is not used as a hardcoded winner. Thread affinity and deployment remain the parent controller's responsibility.

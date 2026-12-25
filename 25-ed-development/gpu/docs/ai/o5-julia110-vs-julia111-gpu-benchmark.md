# O(5) native exact-L GPU: Julia 1.10.12 versus 1.11.7

Updated: 2026-09-14 (Asia/Shanghai)

## Decision

Julia 1.11.7 now completes the full native exact-L O(5) GPU calculation for
N=6, 7, and 8. The Windows startup failure was fixed without changing the
Hamiltonian, basis, solver, precision, or pinned numerical packages.

The performance decision depends on the workload:

- For a fresh Julia process that performs one calculation, keep Julia
  1.10.12. Julia 1.11.7 is 19--29% slower in total physical compute and
  18--21% slower in process wall time for N=6--8.
- For a persistent Julia process that performs multiple solves, Julia 1.11.7
  is viable and slightly preferable. At N=8 its warmed eigensolve is 16.7%
  faster and its warmed full calculation is 4.0% faster.

The difference is first-call compilation, not steady GPU execution. Julia
1.11.7 pays about 5.55 seconds more first-call GPU/Krylov compilation than
1.10.12 in the N=8 paired warm-profile experiment.

The comparison branch is `codex/exact-l-julia111-gpu-benchmark`.

## Development required to run Julia 1.11.7

The initial Julia 1.11.7 failures were reproducible outside the O(5) code:

- compiled modules enabled: Windows `pipe_open: bad file descriptor (EBADF)`
  in Julia's `create_expr_cache`;
- compiled modules disabled: Julia core access violation during the full GPU
  Krylov path.

The implemented runtime layer consists of:

1. A narrow Julia-1.11-on-Windows compilecache transport workaround. It
   preserves Julia's cache payload and flags but uses temporary files instead
   of the failing redirected `PipeEndpoint`.
2. A cache-only `chmod` guard for the managed Windows volume, which reports
   `EINVAL` for Julia's POSIX-style cache permission update.
3. A dependency-ordered bootstrap for CUDA, KrylovKit, FuzzifiED, Arpack, and
   FuzzySphereLDiag, including the package-manager and REPL precompile-workload
   exclusions required only while building caches on this host.
4. An isolated Julia 1.11 project and ASCII-path first depot. CUDA.jl 5.11.3,
   KrylovKit 0.10.4, FuzzifiED 1.3.0, and CUDA runtime 12.9 remain pinned to the
   same versions used by the Julia 1.10 control.

These changes affect package-cache creation only. The same GPU module and
driver hashes were used in all twelve formal measurements.

## Formal protocol

- GPU: NVIDIA GeForce RTX 4070, 12,282 MiB reported by `nvidia-smi`;
- driver: 616.92; CUDA driver API 13.4; CUDA runtime 12.9;
- physical sector: ordinary O(5), `00p`, exact `L=0`;
- Hamiltonian: `density - 0.197 * gradient - 0.0985 * field`;
- FP64, KrylovKit Arnoldi, `solve_states=16`, report eight states,
  `ncv=80`, `eig_tol=1e-8`;
- one Julia thread and one BLAS thread;
- two fresh processes per `(N, Julia)` pair;
- run order reversed in the second repetition;
- tables report medians of the two repetitions.

`total compute` starts inside the physical solver and contains basis,
coefficient projection, sparse operator construction, H2D, eigensolve, D2H,
and validation. `process wall` additionally includes Julia/package startup
and method loading. The one-time dependency bootstrap is outside both timers.

## Fresh-process timing

Times are seconds; each cell is Julia 1.10.12 / 1.11.7.

| N | build | GPU eigensolve | transfer + post | total compute | process wall | 1.11 total relative speed |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 2.099 / 2.364 | 8.554 / 13.472 | 2.964 / 3.162 | 13.664 / 19.048 | 33.835 / 41.018 | 0.717x |
| 7 | 3.064 / 3.495 | 9.039 / 14.238 | 2.663 / 2.979 | 14.954 / 20.920 | 33.837 / 40.980 | 0.715x |
| 8 | 14.374 / 14.318 | 9.707 / 15.215 | 2.480 / 3.456 | 26.732 / 33.206 | 45.759 / 54.187 | 0.805x |

The Arnoldi operator count is the same across runtimes at N=6 and N=7
(108 and 138). At N=8 it is 254--255 for Julia 1.10 and 254 for Julia 1.11.
The roughly 1.56--1.58x first-call eigensolve time is therefore not caused by
Julia 1.11 taking more Krylov iterations.

## Warmed-process attribution

N=8 was solved twice in the same process with the same matrix, starting
vector, and solver contract.

| Julia | pass | build | GPU eigensolve | total compute | Arnoldi ops |
|---:|---:|---:|---:|---:|---:|
| 1.10.12 | first | 13.858 | 10.183 | 26.528 | 255 |
| 1.10.12 | second | 11.256 | 2.670 | 14.000 | 254 |
| 1.11.7 | first | 14.289 | 15.354 | 32.664 | 254 |
| 1.11.7 | second | 11.116 | 2.288 | 13.457 | 254 |

Subtracting the second eigensolve from the first estimates 7.514 seconds of
first-call overhead in Julia 1.10 and 13.066 seconds in Julia 1.11. The
5.552-second difference accounts for essentially the complete formal N=8
eigensolve gap (15.215 minus 9.707 = 5.508 seconds). Once warm, Julia 1.11 is
1.167x faster in eigensolve and 1.040x faster in total compute.

This attribution is a paired diagnostic rather than a replacement for the
fresh-process benchmark. It describes the expected behavior of a persistent
worker or a coupling scan that reuses one Julia process.

## Memory

The primary GPU metric is the process-owned CUDA stream-ordered memory-pool
high-water mark. The WDDM device-wide telemetry includes a 4+ GiB desktop
baseline and unrelated activity, so it is retained only as secondary evidence.

| N | CUDA used high 1.10 / 1.11 | 1.11 change | reserved high 1.10 / 1.11 | peak CPU working set 1.10 / 1.11 |
|---:|---:|---:|---:|---:|
| 6 | 0.819 / 0.906 MiB | +10.6% | 32 / 32 MiB | 1.496 / 1.533 GiB |
| 7 | 6.038 / 6.044 MiB | +0.1% | 32 / 32 MiB | 1.505 / 1.527 GiB |
| 8 | 90.19 / 80.22 MiB | **-11.1%** | 160 / 128 MiB | 2.538 / 2.814 GiB |

At the largest tested case, Julia 1.11 uses about 11% less active CUDA-pool
memory and reserves 20% less, but its host working-set peak is about 10.9%
higher. The median WDDM increments are 224/437.5, 313.5/254.5, and 568/474
MiB for Julia 1.10/1.11 at N=6/7/8; they are too noisy to supersede the CUDA
pool measurement.

## Correctness

All twelve formal runs and all four warm-profile passes completed with no
error markers.

- maximum cross-runtime difference among the first eight energies:
  `1.55e-15`;
- maximum warm-profile cross-pass energy difference: `1.50e-15`;
- maximum GPU/CPU matvec relative error: `3.55e-16`;
- maximum Arnoldi/physical residual: `8.72e-9`;
- maximum orthogonality defect: `1.02e-14`;
- maximum N=6 error against the frozen old-method spectrum: `4.89e-15`.

The vector-subspace caveat from the earlier benchmark remains: the eighth and
ninth states are degenerate, and the 16-state cutoff can intersect a higher
degenerate cluster. These results establish the requested first-eight energy
agreement and performance protocol, not equality of a complete truncated
degenerate invariant subspace.

## Artifacts

- Machine-readable formal and warm summary:
  `results/julia-runtime-comparison/systematic-20260914T142300000Z/systematic_summary.json`
- Per-run table:
  `results/julia-runtime-comparison/systematic-20260914T142300000Z/runs.csv`
- Twelve run directories and four warm-profile pass directories live under
  the same result root.
- Runtime launcher: `scripts/run_o5_native_exact_l_runtime_compare.ps1`
- Reproducible two-version batch: `scripts/run_o5_julia110_vs_111_systematic.ps1`
- Aggregator: `scripts/summarize_o5_julia_runtime_comparison.ps1`
- Julia 1.11 bootstrap: `scripts/bootstrap_julia111_windows_precompile.jl`
- Compilecache workaround: `scripts/Julia111WindowsCompilecache.jl`
- Isolated Julia 1.11 environment: `environments/julia-1.11-gpu/`

The earlier failure artifacts under
`results/julia-runtime-comparison/20260914-exactl-gpu/` are retained as the
pre-fix diagnostic record; they are not included in the formal medians.

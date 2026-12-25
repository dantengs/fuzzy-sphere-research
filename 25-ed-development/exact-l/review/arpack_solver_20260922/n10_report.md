# N10 solver-only bounded comparison, 2026-09-22

Job 2707 finished both requested probes. The initial launcher-only job 2705 failed before Julia started because `/usr/bin/time` was absent; the retry uses in-process instrumentation. Existing production jobs and artifacts were not modified. Slurm accounting storage is disabled, so no `sacct` full-process peak is available.

This is the original **alpha exact-L scalar N10 operator**, not the beta direct-SO(5) N10 operator. It was restored read-only from `/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921/results/n10`, using the original deployed source under that directory's `code` sibling. Saved full channel ordering was checked and the saved compact isometry reused. Dimension 119,999; coupling -0.9437. Hamiltonian preparation took 125.456 s, excluded from both solver times. No C2 operator was needed or assembled for this probe.

Both methods ran sequentially on the same Hamiltonian and allocation, example-node-512-0, 96 Julia threads, one BLAS thread, nev=8, capacity/ncv=160, relative tolerance 1e-8, RNG42. Baseline uses its production-default MGS orthogonalization. The soft solver limit was 90 s checked before operator calls; a block application or orthogonalization can overrun. Toy warmups ran before preparation; concrete N10 solver specialization compilation may remain in reported times.

| Measurement | block_ritz | ARPACK |
|---|---:|---:|
| Outcome | deadline truncated | returned 8 pairs |
| Timed wall time | 92.844 s | 82.140 s |
| Operator time | 89.820 s | 78.452 s |
| Other solver time | 3.024 s | 3.688 s |
| Vector actions | 180 | 168 |
| Mean CPU cores used | 71.46 | 72.81 |
| Allocation CPU utilization | 74.43% | 75.85% |
| Maximum absolute H residual | unavailable | 8.19e-14 |

ARPACK reports nmult=160 and niter=1; its timed 168 actions include 8 independently recomputed residuals. The residuals satisfy the same 1e-7 absolute threshold used by the block solver. Baseline did not return within this cap, so this run does not measure its convergence time and does not establish a completed-solve speedup ratio. These local residuals do not establish degeneracy/multiplicity coverage or that all lowest states were found; no spectrum, C2 labels, or physical result was exported or accepted.

The action dominates both timings. CPU utilization did not decrease in this one matched allocation, but this is not a repeated scaling study. Cumulative process HWM was already 12,569,196 KiB (11.987 GiB) before both solves and remained unchanged; it cannot establish per-solver peak memory or a memory improvement. Post-solve RSS was 9,942,076 KiB for block_ritz and 9,964,016 KiB for ARPACK in the same process; baseline heap retention/order effects remain.

Evidence: `n10_measurement.toml`, `n10_job.txt`, `n10-2707.out`, `n10-2705.out`, `n10_probe.jl`, `n10_run.sbatch`. Deployed `action.jl` SHA256 `9a1182f64636980370915d550ef1ec0cfacffa1dc3ed43f86aeead4cf8c537b7`; baseline `solvers.jl` SHA256 `d7be4545843ad4a729118a8c259d7341e57f930ea9deddb1e807810597bf6109`. Both file hashes match the local `alpha_0.2.0_forecast_fresh` copy.

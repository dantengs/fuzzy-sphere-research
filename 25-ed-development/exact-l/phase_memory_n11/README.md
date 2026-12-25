# N11 `(sA,sB,L)=(1,2,2)` execution-order experiment

This directory is outside the frozen `Zhou_v0.0.3` worktree. The frozen
runner, Casimir helper, package, and N11 segment checkpoint remain unchanged.
`phase_pair.jl` copies the runner's 26 model-construction lines in their
original order, then invokes the same `BuildSegOperators`, `BuildCompSpace`,
`BuildCompOperator`, and full operator-vector products.

The N11 protocol uses three sequential fresh Julia processes on one
`example-node-384-4` allocation, 64 distinct physical cores, BLAS one thread:

| Variant | Segment builder | Order |
| --- | --- | --- |
| A | Frozen original | H segment, C2 segment, composite space, H assembly/action, C2 assembly/action |
| B | Frozen original | H segment, composite space, H assembly/action, release H and full GC, C2 segment/assembly/action |
| C | Separately copied tiled package | Same phased order as B; tile width 32 |

All three use the existing g-independent N11 segment payload SHA-256
`1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5`,
the measured `g*=0.9753477137817606`, and exact composite dimension
`8,488,658`. A creates a deterministic normalized Float64 `psi.f64`; B and C
read those exact bytes. The benchmark does no eigensolve. It writes every
element of Hψ and C2ψ, their SHA-256 values and norms, stage wall time and
`/proc/self/status` VmRSS/VmHWM, and whole-process wall/HWM. The launcher
records GNU time MaxRSS when `/usr/bin/time` exists, otherwise an explicit
unavailable marker and Bash time. `compare_vectors.py` checks file SHA,
identical input vectors, and full-vector max absolute and relative L2 errors
for B/A and C/A. Acceptance tolerance is `1e-11` for each action.

The small-N gate used N4 and N6 `(0,0,L0)` with the same A/B/C order and
full-vector comparison. The tiled package also passed an independent
operator/energy gate. See `RESULTS_SMALL_AB_3011.md`,
`RESULTS_SMALL_ABC_3017.md`, and `RESULTS_N11_ABC_3013_3020.md` for
completed receipts and the Job 3020 C confound correction. The combined `run_abc.sbatch` was an unsubmitted
planning launcher; production used `run_n11_ab.sbatch` then
`run_n11_c.sbatch` so C followed the small-N gate and reused Job 3013's
exact A input. The optional B2 two-process repair was prepared locally
but not run. A corrected C′ comparison is pending to isolate the tiled
segment builder's performance.

The memory result measures this one fresh-process pair and cannot be
subtracted from Job 2946's 75.685 GiB whole-run peak. Job 2946 accumulated
cache and earlier block allocations; it is provenance, not a controlled
baseline for this experiment. The N11 basis checkpoint is read-only.

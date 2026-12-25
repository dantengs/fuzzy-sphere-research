# N=10 SO(5) model construction: original vs optional terms patch

## Scope and provenance

Slurm Job **2850** ran to completion on `example-node-1536-0` on 2026-09-23.
It held an exclusive 20-minute allocation of 96 physical cores, with 96
Julia threads pinned one per core (48 cores per socket), 16 OpenBLAS threads,
and `OMP_NUM_THREADS=1`. The two variants ran sequentially in the same job.
The full job took 14:48; no segment basis, composite space, Hamiltonian
matrix, or eigensolve was built.

Both package trees were copied from the same FuzzifiED 2.0.1 deployment. A
recursive comparison found only `src/core/term.jl` different. Its original
SHA-256 was `9c35a885ee65f00dd087948c6e85ed9071d393868757a86045129f7de45c4758`;
the patch SHA-256 was
`e2d5d3b382da5424364a72e9d5312b57ba1df530054c32f98b5a51e34b8698e9`.
The benchmark repeated the N=10 model-construction calls from the archived
SO(5) script with (g=0.9437), including all density, pairing, and global
Casimir `CoupleDecomps` calls. Each variant used one warmup pass followed by
three measured passes. The same script hashed every stage's terms, angular
components, channels, and coefficients after timing the stage.

## Equivalence

All **23 stages** had identical coefficient hashes after canonical sorting
and rounding each real and imaginary coefficient to 13 significant digits.
The final Hamiltonian and global Casimir each had **16 and 22 channels** in
both variants. Exact bitwise hashes differed in 18 stages, consistent with
changed floating-point accumulation order. The rounded hash also includes
term strings and channel labels, so it would detect changed support or
channel structure. This is a model-level construction check, not an
eigenspectrum check.

## Measured function time

Median of the three measured passes, excluding warmup and the subsequent
canonical hashing:

| Stage | Original | Patch | Ratio |
|---|---:|---:|---:|
| `GetPairingMod` | 1.015 s | 0.025 ms | 40,000× |
| `GetDensityMod` | 1.133 s | 0.024 ms | 46,000× |
| `CoupleDecomps_nn` | 3.609 s | 58.2 ms | 62× |
| `CoupleDecomps_pair_dag_delta` | 3.669 s | 18.9 ms | 194× |
| `CoupleDecomps_pair_delta_dag` | 3.517 s | 39.5 ms | 89× |
| `CoupleDecomps_C2_nn` | 3.646 s | 35.8 ms | 102× |
| `CoupleDecomps_C2_pair_dag_delta` | 3.749 s | 40.0 ms | 94× |
| `CoupleDecomps_C2_pair_delta_dag` | 3.767 s | 19.4 ms | 194× |
| **Sum of all 23 timed stages, per pass** | **23.99–24.34 s** | **0.223–0.237 s** | **about 100×** |

`GetDenIntTerms` and `GetPairIntTerms` themselves took 2–8 ms in the original,
and 2–3 ms with the patch. Their benefit is modest. The major cost was
repeated small `SimplifyTerms` calls while constructing angular components:
96 threads handled very little algebra each but incurred large scheduler and
aggregation overhead. The six `CoupleDecomps` stages accounted for most of
the original timed construction cost.

The original timed stages consumed about **1,324 CPU seconds** per pass
for 24 wall seconds, versus about **0.98 CPU seconds** for the patched pass.
This measures process CPU time across all Julia threads and indicates
substantial wasted thread activity in the original model setup. It does not
mean the whole N=10 eigensolve is 100× faster.

## Whole-process receipts and limits

`/usr/bin/time -v` recorded original/patched elapsed times of **13:16.62 /
1:31.44**, total user+system CPU time of approximately **39,717 /
149 seconds**, and maximum RSS of **1,516,652 / 580,032 KiB**. The process
times include Julia startup, precompilation, warmup, three repeats, and
canonical hashing; the hashing was intentionally outside the stage timers
and was expensive, especially for the original output. The RSS figures also
include compilation and hash data. They are not isolated memory costs of
`SimplifyTerms`, nor estimates of the full N=10 peak. The original recorded
330 million voluntary context switches, versus 50,557 patched.

The benchmark measured roughly **24 seconds less per one-time N=10 model
setup** on this Xeon configuration. Canonical hashing materialized lazy
angular modes between timed calls, so the exact saving in the uninstrumented
production script is not measured here. Even a 24-second saving would be
around one percent of the earlier 36-minute full 18-block job. The immediate
checkpointed N=10 rerun should therefore prioritize
recoverability and the physical (C_2) classification fix; this patch can
remain optional despite its clear construction-phase benefit. A production
merge would also require checking the new floating-point order against the
desired spectral tolerances.

The raw stage records, Slurm log, and `/usr/bin/time` receipts are in
`../tests/results_2850/`; `../tests/analyze_2850.py` reproduces the stage
medians and hash comparison. Job 2845 was an earlier self-owned attempt
cancelled after a redundant whole-operator digest stalled; its partial
original-stage receipt remains in the isolated remote results directory.

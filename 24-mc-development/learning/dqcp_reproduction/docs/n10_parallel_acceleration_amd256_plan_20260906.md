# N=10 DQCP parallel acceleration and AMD-256 plan

State time: 2026-09-06 01:10 Asia/Shanghai.  State version:
`dqcp-n10-parallel-amd256-20260906-v1`.

The user subsequently authorized isolated testing.  This does not authorize
an AMD-heavy production replacement, mutation of the v8 DAG, or automatic
promotion to a 256-thread scientific run.  Node `example-node-384-4` remains
excluded.

## Live transition completed

Light pilot job `426_1` completed with `exit_code=0`,
`validation_status=PASS`, and matching `SUCCESS`/`VALIDATED` SHA-256
`e9594c72c34b5260134e8de6b5e260cc4fadbbb9af2229e47d0a74cf6f95b626`.
The existing light remainder array `427` was therefore changed in place from
`ArrayTaskThrottle=3` to `4`.  No dependency was bypassed and no shard was
duplicated.  Task `427_6` subsequently started on `example-node-384-3`, so the four
eligible AMD nodes `-0/-1/-2/-3` now each run one light pair.  The immutable
remote addendum is

`results/dqcp_full_spectrum_kk_control_20260905_v8/concurrency_addendum_20260906T0008.txt`

with SHA-256
`380607cc62f15141e9e8a5bbc0bbd4fa1d12ccfe142de12f93759418594c0d0d`.

## Isolated benchmark deployed and first baseline queued

The versioned benchmark-only package is

`dqcp_analysis/benchmarks/n10_heavy_runtime_memory_20260906_v1`.

It defines `single48`, `single128`, `single256`, and socket-local `dual128`
profiles, but no profile submits another profile.  Its default `basis`
workload stops after generator/configuration/two-heavy-basis construction; the
full H/L2/C2/cache path is a separate later gate.  It requires Julia and BLAS
at one thread, records the actual FuzzifiED/OpenMP count and physical-core
placement, writes only below the benchmark root, rejects the reserved AMD
host at run time, and treats any non-PASS memory result as HOLD.

Local and remote contract results were: Julia 28/28, shell contract 4/4,
post-run topology contract 2/2, Bash syntax PASS, and all four remote dry-run
profiles PASS (the dual profile resolved rank 0/1 to `Ry=-1/+1`).  The remote
deployment is bound by `deployment_v1_fix3.sha256`.

The real Slurm safety probe was deliberately fail-closed while discovering two
site-specific facts:

- job 503 showed that Slurm spools the submitted script, so wrappers must use
  the explicit versioned `DQCP_BENCH_SCRIPT_DIR` rather than a
  `BASH_SOURCE`-relative sibling path;
- jobs 504/505 showed that this site uses an opaque cgroup-v2 job scope below
  `slurmstepd.scope`, not a `job_<id>` directory.

Both issues were repaired and re-hashed before any heavy allocation.  Probe
506 then completed `0:0`, wrote `PROBE_PASS`, verified `PID=PGID=SID`, sampled
the job-scope `memory.current`, `memory.peak`, swap and OOM counters, observed a
6,594,560-byte peak, and saw zero swap/OOM events with an empty stderr.

After an independent GO review, exactly one first-stage baseline was submitted:

- Slurm array job `508_[3]`, profile `single48`, workload `basis`;
- AMD, exclusive node, 48 physical threads, `--mem=360G`;
- `--exclude=example-node-384-4`;
- `Dependency=afterany:427_*`, so it cannot become eligible until the existing
  N=10 light array is terminal;
- initial state `PENDING (Dependency)` at 2026-09-06 01:09 +08:00.

The immutable submission receipt is
`benchmarks/dqcp_n10_heavy_runtime_memory_20260906_v1/submissions/job_508.receipt`
with SHA-256
`147cb57ab744d5d23359a7ecc5cfd8bebe48e67abab0319c56096d058bff34c4`.
No 128-, 256-, dual128-, cache-, or repeated-baseline job has been submitted.

## Why 256 OpenMP threads is not an immediate fix

Each EPYC 9755 node has two 128-core sockets, SMT2, hence 256 physical and 512
logical CPUs.  The current worker nevertheless enforces `--num-th=48`; Julia
and BLAS are single-threaded and FuzzifiED/OpenMP uses 48 threads.  The current
Intel heavy job reserves 96 physical cores but also uses only 48 OpenMP
threads.

The pinned FuzzifiED sparse constructor and matrix-vector kernel allocate a
length-`D` private Float64 work vector per OpenMP thread and reduce full vectors
through a critical section.  For heavy-sector dimension `D=21,794,580`, this
scratch is `8*T*D` bytes:

| OpenMP threads | private scratch |
|---:|---:|
| 48 | 7.79 GiB |
| 128 | 20.78 GiB |
| 256 | 41.57 GiB |

Changing 48 directly to 256 therefore adds about 33.8 GiB of scratch and makes
the serialized reduction move about 134 GB decimal per matvec, in addition to
streaming the sparse matrix.  Allocation of all cores is schedulable, but
effective use of all cores has not been demonstrated.

## Memory feasibility

Static heavy-pair modeling gives a likely H-eigensolve peak near 142--145 GiB
at 48 OpenMP threads and 176--179 GiB at 256 threads.  Allowing for unknown K
nonzeros, allocator retention, NUMA effects, and unmeasured transients gives a
conservative 220--280 GiB planning band.  This makes an AMD run plausible but
not yet proven.

The completed light pilot provides additional structural evidence: its two
serialized 72-state caches are 6.318 and 6.336 GB, and its cross-sector K
matrix has 3,342,616,218 stored entries.  The run passed all scientific gates.
It does not provide a terminal memory peak because cluster accounting is
disabled and the v8 script did not persist cgroup `memory.peak`; the last live
compute-step sample was about 101 GiB.  Persisting phase/cgroup telemetry is
therefore mandatory in v9.

An EPYC node advertises `RealMemory=376000M` (about 367.2 GiB).  Slurm converts
`--mem=360G` to 368640M, leaving only 7360M (about 7.2 GiB) outside the job.
Admission must therefore require two repeated cgroup `memory.peak` readings at
or below 330 GiB and stop at 340 GiB; merely remaining below 360 GiB is not a
safe criterion.

## Recommended v9 architecture

1. Make the FuzzifiED thread count a versioned runtime parameter and preserve
   Julia/BLAS at one thread with nested OpenMP disabled.
2. Split the two `R_y` sectors into independent immutable cache stages.  The
   preferred all-core experiment is two socket-local processes at 128 OpenMP
   threads each, followed by a separately validated K stage.
3. Store one dense state matrix plus column metadata instead of copying 72
   state columns and rebuilding them with `hcat`; expected transient saving is
   about 23.4 GiB for a newly computed heavy sector.
4. Use in-place state ordering/preallocated multiplication and add GC/lifetime
   barriers after the 96-to-72 truncation; avoid one approximately 15 GiB
   reorder copy.
5. Do not keep H, L2 and C2 live together.  Recompute a validation operator if
   necessary rather than overlapping sparse matrices; avoid about 12--13 GiB
   of L2/C2 overlap.
6. Stream K applications into compact `X_target' * K * X_source` blocks; do not
   retain all K images.  Longer term, replace the per-thread full-vector sparse
   kernel by row/segment partitioning or a deterministic hierarchical reduction
   with O(D), not O(TD), scratch.
7. Keep 96 oversolved states until the 72/73 degeneracy boundary is checked.
   Test `ncv=128` separately; adopt it only if convergence and projector-level
   equivalence pass.

## Benchmark and production gates

Run a versioned, non-production scaling matrix on healthy AMD nodes at
48, 128, and 256 OpenMP threads, plus the proposed 2x128 sector split.  Capture
phase times, CPU efficiency, affinity/NUMA placement, operator nnz, cgroup
`memory.current`/`memory.peak`, process `VmHWM`, GC live bytes, and semantic
output fingerprints.

Call 256-core execution useful only if its dominant phase is at least twice as
fast as 48 threads, at least 15% faster than 128, no major phase regresses by
more than 10%, and numerical gates are unchanged.  Require cgroup peak at most
330 GiB in two runs; stop above 340 GiB, on swap, OOM events, residual failure,
or a changed basis/operator identity.

An AMD-heavy production replacement is a new resource class.  It needs new
versioned code, manifest and result root, explicit approval, and a nonduplicating DAG
transition: pending Intel job `429` cannot coexist with its replacement, and
merge job `430` must depend on the exact replacement producer ID.

## State delta

COMPLETED: safe light-array concurrency increased from three to four after the
validated pilot; the isolated benchmark package passed local/remote contracts;
the cgroup protection path passed on real Slurm probe 506; first-stage job 508
was submitted behind `afterany:427`.

EVIDENCE: live Slurm topology/dependency inspection, current v8 worker and
FuzzifiED source audit, static allocation ledger, deployment hashes, probe
503--506 diagnostics, and independent preflight review.

NEW_CONCLUSIONS: AMD-heavy memory is plausible below the operational gate, but
single-process 256-thread scaling is currently unsupported and likely poor.
The leading all-core design is two independent 128-thread sector stages plus a
streamed K stage.

UNRESOLVED: terminal heavy-pilot peak and nnz; job 508 basis-stage peak and
timings; allocator retention; measured 48/128/256 scaling; full-cache memory;
and 2x128 simultaneous cgroup peak.

NEXT_ACTION: preserve the running v8 DAG and wait for job 508.  Review its raw
affinity, runtime-threading, phase and cgroup evidence.  Submit no later stage
until that review returns PROCEED; even then progression remains manual and
starts with a second `single48/basis` repetition rather than jumping to 256.

CONFIDENCE: high for topology, dependency integrity and the thread-scratch
diagnosis; medium for the 220--280 GiB peak band until measured.

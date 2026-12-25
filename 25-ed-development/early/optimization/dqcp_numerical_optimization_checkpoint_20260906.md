# DQCP numerical optimization checkpoint — 2026-09-06 20:33 +08

## Outcome and evidence tier

- The healthy production chain was not cancelled or modified:
  `518_8 -> 519 -> 520 -> 521 -> 522`.
- An isolated basis-only diagnostic now runs concurrently as Slurm job `527`
  on `example-node-384-0`; production job `518_8` remains on
  `example-node-512-0`.
- Diagnostic claim status: `benchmark_diagnostic_only` / `computed_unvalidated`.
  Job 527 does not produce or publish an eigencache or scientific result.
- The hourly `dqcp-v8` heartbeat was extended to monitor both the production
  chain and job 527 through the existing read-only monitor agent.

## Active jobs

| Job | Role | Node | Requested envelope | Status at checkpoint |
|---|---|---|---|---|
| `518_8` | N=10 production pair 15--16 | `example-node-512-0` | 96 physical cores, 450 GiB, exclusive | RUNNING |
| `527` | v6 task-3 basis reproducibility/memory diagnostic | `example-node-384-0` | 48 physical threads, 350 GiB allocation, 330 GiB guard, exclusive | RUNNING build1 |
| `519--522` | merge, validate, postprocess, Stage-C | dependency chain | unchanged | PENDING dependency |

The first job-527 telemetry showed a real Slurm step cgroup, CPU affinity
`0-47,256-303`, NUMA nodes `0-1`, peak about 338 MiB during startup, zero swap,
and zero `oom`, `oom_kill`, and `oom_group_kill` events. This is an early
startup observation, not the final basis memory peak.

## V6 admission and reproducibility contract

- Immutable package root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v6`
- Results root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/n10_heavy_basis_benchmark_20260906_v6`
- Control/log root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v6`
- Package-manifest SHA-256:
  `7abe2d6913c4834768dd963f13c18d7554a3a09327484487f796618444b4bf08`
- Probe `526`: `COMPLETED`, `ExitCode=0:0`, complete PASS receipt.
- Job 527 runs two independent, sequential Julia/FuzzifiED processes in
  `build1/` and `build2/`. Each process reports its own PID, PGID, affinity,
  and exact task cgroup before a barrier releases numerical work.
- Each build is guarded against `memory.current` or `memory.peak` above
  330 GiB, any swap, and any OOM event. A guard failure terminates the payload
  process group.
- The active-coordinate digest never reads projected-out `cffac` storage. It
  validates and hashes the active `grsz/grel/cfgr/cffac` relation, all defined
  configurations, exact Ry-specific dimensions, and little-endian encoding.
- The two scientific fingerprints must be byte-identical before the final
  diagnostic marker can be written.

## Preserved failed probes

- v4 probe `524`: failed before numerical work because `setsid` is absent on
  the compute image.
- v5 probe `525`: failed before numerical work because this Slurm build uses
  raw `execve` for task payloads and does not search `PATH` for `bash`.
- v6 uses absolute `/bin/bash` and passed the same real cgroup/kill-propagation
  probe as job `526`.

No failed deployment was overwritten or reused.

## Optimization decisions

### Applied now

1. Preserve the healthy production job and use a disjoint idle AMD node for
   diagnostic work.
2. Fix the scientific/runtime identity at Julia 1.10.12, FuzzifiED 1.3.0,
   FuzzifiED_jll 1.2.4+0, and exact project/plan/generator/source hashes.
3. Measure two independent 48-thread basis builds with real cgroup telemetry
   before considering any wider thread count or cache computation.

### Recommended for a future production DAG

1. Split a pair into two direction jobs, not four individual channels:
   `Ry=-1 -> +1` handles channels 17/18, and `Ry=+1 -> -1` handles channels
   19/20. Channels in the same direction should share one large `OpMat` and
   remain sequential inside that process.
2. Give each sector-cache and direction producer a disjoint writer root.
   Add an exact-set pair merger/validator that rejects missing, duplicate,
   extra, cross-Ry, or mixed-cache channels.
3. After the merged ledger validator, full-spectrum and projected-OPE Stage-C
   extrapolations may branch independently and join at a final publication
   gate. The expected wall-time gain is small because these stages are tiny.

### Explicitly not admitted

- No 128-thread, 256-thread, or dual-process run.
- No cache/eigensolver benchmark. FuzzifiED 1.3's native eigensolver wrapper
  must first be repaired and regression-tested with a `dim x (nev+1)` state
  buffer, `GC.@preserve`, and `nev+2 <= ncv <= dim`.
- No cancellation or repartitioning of production job 518_8.
- No change to the serial exact merge -> independent validation -> publication
  gate.

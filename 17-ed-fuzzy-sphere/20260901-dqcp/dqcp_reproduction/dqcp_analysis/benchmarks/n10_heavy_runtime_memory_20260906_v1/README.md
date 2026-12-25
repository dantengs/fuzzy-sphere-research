# N=10 heavy runtime/memory benchmark — 20260906 v1

This directory is an isolated, benchmark-only harness. It does not source, edit, or publish to the v8 production result root, and none of these scripts submit a job. The four `slurm_*.sh` files are inert launch specifications until an operator explicitly invokes `sbatch`.

## Profiles

| Profile | Slurm tasks | OpenMP threads/task | Sector schedule | Purpose |
|---|---:|---:|---|---|
| `single48` | 1 | 48 | `Ry=-1,+1` sequentially | control |
| `single128` | 1 | 128 | `Ry=-1,+1` sequentially | scaling point |
| `single256` | 1 | 256 | `Ry=-1,+1` sequentially | all-core single-process test |
| `dual128` | 2, one/socket | 128 | rank 0: `Ry=-1`; rank 1: `Ry=+1` | all-core dual-socket test |

Every profile keeps Julia, OpenBLAS, and MKL at one thread. FuzzifiED receives the profile's OpenMP thread count. `OMP_PROC_BIND=spread`, `OMP_PLACES=cores`, `OMP_MAX_ACTIVE_LEVELS=1`, physical-core hints, CPU binding, and local NUMA binding are recorded in the launch plan. The dual profile is a concurrent two-sector cache benchmark; it deliberately does not perform the later pairwise K stage.

The default workload is `basis`, which is the safe first phase: generator terms, shared configurations, and heavy bases only. Set `DQCP_BENCH_WORKLOAD=cache` to include the 96-state H solve, L2/C2 resolution, immutable state serialization, and fingerprint validation. No cache reuse is allowed.

## Mandatory isolation

The output root must have the exact basename:

```text
dqcp_n10_heavy_runtime_memory_20260906_v1
```

An actual run refuses a symlinked root, an existing run directory, a non-Slurm context, a non-AMD-EPYC-9755 host, a resource/profile mismatch, missing input fingerprints, and any shard other than the registered N=10 heavy indices 3 or 8. Outputs are created only under:

```text
$DQCP_BENCH_ROOT/runs/$SLURM_JOB_ID-$PROFILE-s$SLURM_ARRAY_TASK_ID/
```

Required read-only inputs are `DQCP_BENCH_PLAN_DIR` and `DQCP_BENCH_GENERATOR_DIR`. `DQCP_BENCH_ROOT` must be a new benchmark-only tree. Slurm copies submitted scripts into its spool, so every wrapper also requires `DQCP_BENCH_SCRIPT_DIR` to name this deployed, versioned directory explicitly; it does not infer sibling files from `BASH_SOURCE`. The wrappers request `--mem=360G --exclusive` and exclude the reserved `example-node-384-4` node.

## Dry-run first

Dry-run performs no directory creation and no Slurm launch. It renders the full resource/affinity command and asks the Julia worker to validate the profile contract:

```bash
export DQCP_BENCH_ROOT=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/dqcp_n10_heavy_runtime_memory_20260906_v1
export DQCP_BENCH_SCRIPT_DIR=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/benchmarks/n10_heavy_runtime_memory_20260906_v1
export DQCP_BENCH_PLAN_DIR=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6/nm10
export DQCP_BENCH_GENERATOR_DIR=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/generator_n10_compat_20260905_v8
bash run_benchmark_20260906_v1.sh --profile=single48 --workload=basis --shard-index=3 --dry-run
```

Repeat dry-run for `single128`, `single256`, and `dual128`. The dual dry-run validates both rank-to-sector assignments.

## Memory policy

`cgroup_guard_20260906_v1.sh` reads cgroup-v2 `memory.current` and `memory.peak` from the Slurm job ancestor and writes `cgroup_memory.tsv` every two seconds.

- PASS: observed peak at most 330 GiB.
- AMBER: above 330 GiB and at most 340 GiB.
- HARD_ABORT: above 340 GiB.
- HOLD/fail: any nonzero `memory.swap.current`, `oom`, `oom_kill`, or `oom_group_kill`.

On HARD_ABORT the guard sends TERM, then KILL if necessary, only to the separate process group created for this benchmark's `srun` step. It never calls `scancel`, never signals the batch shell's process group, and never targets a production job.

The controller does not assume `setsid` worked: it reads the live child with `ps`, requires `PID == PGID == SID`, requires both PGID and SID to differ from the controller, and records the evidence in `process_group_identity.tsv`. The cgroup guard must publish a readiness marker before heavy work is allowed to continue.

An amber run writes `MEMORY_AMBER_HOLD` and `BENCHMARK_DIAGNOSTIC_COMPLETE`, then exits before comparison or admission. It never writes `CACHE_USABLE` or `BENCHMARK_COMPLETE`; a cache workload may retain `BENCHMARK_RAW_COMPLETE` solely as diagnostic evidence. Operational memory acceptance requires two completed repetitions with cgroup peak no greater than 330 GiB. OOM/swap HOLD and hard-abort runs receive explicit markers and are never admitted.

## Evidence and fingerprint contract

Each worker writes:

- `runtime_metadata.tsv`: process/rank, Julia/OpenMP/BLAS settings, Slurm IDs, CPU and memory-node affinity, cgroup path/current/peak;
- `phases.tsv`: begin/end/error events and cgroup snapshots for generator/terms, configurations, each basis, and each H/L2/C2 cache computation;
- basis or sector fingerprints;
- `WORKER_COMPLETE` only after the selected workload succeeds.

The controller records the rendered launch command, environment, `lscpu` topology, NUMA hardware, Slurm allocation, cgroup time series, exit status, and a fingerprint manifest.

The cache fingerprint binds exact SHA-256 values for the benchmark worker/contract, production worker, shard plan, generator inputs, and serialized state cache. It also records the full ordered energy/L2/C2/residual table and aggregate validation gates. Cross-profile acceptance is semantic rather than raw-file-bitwise: dimensions and state counts must match exactly; existing H/L2/C2 residual limits (`5e-7`), orthogonality (`1e-8`), and energy/quantum-number tolerances must pass; degenerate blocks are compared through overlap singular values/projectors, so state signs or internal block rotations do not cause a false failure.

The contract function `compare_level_sets` implements the gauge-invariant block-projector check for loaded reference/candidate level sets. Raw state-cache SHA equality is a strict reproducibility diagnostic, not the cross-thread physics gate.

The worker fails before allocation unless Julia has one thread, runtime BLAS has one thread, `OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`, the OpenMP settings exactly match the selected profile, and `FuzzifiED.NumThreads` equals the requested OpenMP count. The post-run gate maps every allowed logical CPU through `lscpu_topology.txt` to unique `(socket, core)` identities. It requires at least 48/128/256 physical cores as applicable; dual128 additionally requires disjoint physical-core and `numactl` memory-binding sets.

The Slurm wrappers exclude `example-node-384-4`, and the runner independently checks `hostname -s` and fails closed if it nevertheless lands on that reserved host.

Cache output is not marked usable merely because computation exits successfully. Without `DQCP_BENCH_REFERENCE_ROOT`, it receives only `BENCHMARK_RAW_COMPLETE` and `COMPARISON_REQUIRED`. Point a later isolated run at that reference:

```bash
export DQCP_BENCH_REFERENCE_ROOT=/.../benchmarks/dqcp_n10_heavy_runtime_memory_20260906_v1/runs/REFERENCE_RUN
bash run_benchmark_20260906_v1.sh --profile=single48 --workload=cache --shard-index=3
```

The controller invokes the equivalent explicit comparison command:

```bash
julia --project=/.../project compare_benchmark_outputs_20260906_v1.jl \
  --reference=/.../REFERENCE_RUN --candidate=/.../CANDIDATE_RUN \
  --out=/.../CANDIDATE_RUN/comparison.tsv
```

Only successful scalar, residual, input-fingerprint, and degenerate-projector comparison writes `COMPARISON_PASS`; only then does the controller write `CACHE_USABLE` and `BENCHMARK_COMPLETE`. Fingerprints additionally bind `physical_multiplet_membership.csv`, `e0`, the required energy ceiling, `ncv`, saved-state count, and eigensolver tolerance.

## Required progression

1. Dry-run all four profiles.
2. Run `single48` with `basis` twice.
3. If both peaks are PASS, run `single48` with `cache` twice.
4. Only then run `single128`, followed by `single256` or `dual128` one at a time.
5. Do not call 256 cores effective unless the dominant cache phase is at least 2x faster than 48 threads, at least 15% faster than 128 threads, and remains below the 330 GiB gate.

No script in this directory invokes `sbatch`; submission remains an external, explicit operator action.

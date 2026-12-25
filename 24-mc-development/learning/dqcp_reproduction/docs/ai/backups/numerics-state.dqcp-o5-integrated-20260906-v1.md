# SO(5)/O(5) numerical project state

State version: `dqcp-o5-integrated-20260906-v1`

Updated: 2026-09-06 13:10 +08:00

## Scope and source tasks

- SO(5) DQCP computation: `research-notes`.
- Ordinary O(5) vector-model computation: `research-notes`.
- Both former hourly automations are closed. Do not recreate monitoring unless the
  user explicitly requests it. A future monitor must reuse one fixed Luna-medium
  subagent and stop on the first failure or terminal completion.

## DQCP confirmed state

- N=10 v8 has 9 `SUCCESS` and 9 `VALIDATED` shards and no failed shard.
- Slurm `429_8` is the final heavy pair `n10_pair_15_16`; at 2026-09-06
  12:54 +08 it was running on `xeon8474c-512-0`, had completed configuration
  generation, and had produced a first basis of dimension 21,783,109.
- The downstream immutable DAG is `429_8 -> 430 -> 431 -> 432 -> 441`.
  Do not alter or bypass these dependencies.
- The failed AMD benchmark v1/job 508 measured no scientific workload: Julia
  could not see FuzzifiED. It is diagnostic history and must not be retried.
- Recovery package v2 is
  `dqcp_analysis/benchmarks/n10_heavy_runtime_memory_20260906_v2`. It pins the
  production depot, Julia 1.10.12, FuzzifiED 1.3.0, package hashes, and a mandatory
  1 CPU/1 GiB compute-node probe.

## Ordinary O(5) confirmed state

- The N=10 seven-sector coarse cache and merge completed successfully.
- Slurm job 112 (`00m`) exited 0 after about 13 h 21 min with an observed peak
  near 205 GiB. Merge job 118 exited 0 and passed exact `expected7`, canonical
  identity, and cache-hash checks.
- The immutable source snapshot is
  `/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/fitz_f7e1013`.
- Control and merged-result roots are respectively
  `/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10scale_f7e1013_control`
  and
  `/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10scale_f7e1013_merge`.
- These coarse results remain `physical_accepted=false`. No resource-acceptance,
  cache-only coarse point, or fine-sector production job is released by this
  state record.

## Evidence boundary

The ordinary O(5) 205 GiB measurement is useful as a hardware/runtime prior but
is not evidence for the DQCP heavy-pair peak. DQCP admission on EPYC 9755 requires
its own job-scoped cgroup telemetry. Never infer DQCP memory acceptance from the
ordinary O(5) result or infer physical acceptance from resource success.

## Current gates and decisions

1. Verify the DQCP v2 package byte-for-byte after deployment.
2. Require a compute-node probe on `example-node-384-0..3`; `-4` is forbidden.
3. Only after probe PASS, run one `single48/basis` heavy-pair benchmark.
4. DQCP memory gate: at most 330 GiB twice is PASS; 330--340 GiB is HOLD;
   above 340 GiB, any swap, or any OOM is abort/HOLD.
5. Do not submit `single128`, `single256`, `dual128`, cache, or a second repeat
   until the first 48-core basis result has been reviewed.
6. Preserve the N=10 production DAG. N=11 begins with a non-materializing,
   independently cross-checked count-only census after the N=10 terminal gate;
   it does not start with a monolithic scientific diagonalization.

## Active phase checkpoint

- Local v2 Python/static validation: PASS (7/7 tests plus manifest verification).
- Remote package/runtime/probe verification: blocked before file transfer by the
  escalation reviewer. The isolated v2 source-directory skeleton and benchmark
  `probes` directory exist, but contain no uploaded regular files. No Slurm job
  was submitted. Resume only after the user explicitly authorizes transfer of
  the v2 benchmark scripts and `PROVENANCE.tsv` payload to ResearchCluster.
- N=10 production: active, final shard running.
- N=11: planned, not submitted.
- Ordinary O(5) next scientific phase: not submitted by this workstream.


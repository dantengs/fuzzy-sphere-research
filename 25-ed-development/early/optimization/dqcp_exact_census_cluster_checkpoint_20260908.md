# DQCP exact census cluster-example checkpoint (2026-09-08)

## Scope and evidence level

- Task: exact non-materializing SO(5) DQCP sector census, not Hamiltonian construction or ED.
- Branch: `codex/so5-dqcp-n11-census-scale`
- Frozen revision: `eada2b0d18cf6c459e942980685407d293ac462f`
- Evidence tier: `numerically_validated`
- Frozen package: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/dqcp_exact_census_20260908_eada2b0d18cf_v3`
- Validated result root: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_dqcp_exact_census_20260908_eada2b0d18cf_v3_wave2`

## Preflight and failure evidence

- Local: 7 unit tests passed.
- Cluster v2 preflight correctly failed before submission because cluster-example Python 3.9 lacks `int.bit_count`; fixed with a compatibility path and republished as v3.
- Direct-script Slurm job 1082 failed before the shell body produced output. Jobs 1083/1084 were dependency-blocked and cancelled.
- `srun` diagnostic and batch-wrapper smoke job 1086 then passed. The production wave used `sbatch --wrap="exec bash <frozen-script>"`.

## Controlled benchmark

All CPU percentages are normalized to the requested eight-worker allocation. Slurm exposed both SMT siblings for the eight physical cores (`0-7,128-135` or `0-7,256-263`), so short-interval peaks can exceed 100% from sampling/cgroup jitter; averages are the primary utilization measure.

| Job | N | Workers | Node | Counter time (s) | Monitor wall (s) | Avg cores | Avg CPU | Peak process CPU | cgroup peak | Swap/OOM |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1087 | 10 | 1 | example-node-32-0 | 14.1957 | 14.4741 | 1.4124 | 17.66% | 104.58% | 53.74 MiB | 0 / 0 |
| 1088 | 10 | 8 | example-node-32-0 | 2.7023 | 3.0373 | 5.2915 | 66.14% | 808.10% | 96.15 MiB | 0 / 0 |
| 1089 | 11 | 8 | example-node-384-1 | 3.1795 | 3.4214 | 6.3793 | 79.74% | 809.91% | 118.48 MiB | 0 / 0 |

N=10 same-node A/B:

- Counter speedup: 5.253x (14.1957 s -> 2.7023 s).
- Monitored end-to-end speedup: 4.765x (14.4741 s -> 3.0373 s).
- cgroup CPU time decreased 21.38% (20.4435 CPU-s -> 16.0717 CPU-s).
- cgroup peak memory increased 1.789x (53.74 MiB -> 96.15 MiB), still far below the 4 GiB allocation and 16 GiB guard.
- Five scientific CSV outputs are byte-identical between workers=1 and workers=8.

N=11:

- Exact diagonal configurations: 4,226,944,256.
- Sum of ten parity-pair dimensions: 3,170,217,276.
- Smallest/largest pair dimensions: 263,073,447 / 528,363,490.
- Cluster 8-worker counter time was 3.1795 s versus the earlier Windows single-process local time of about 10.508 s (3.305x faster, cross-machine and cross-Python comparison only).
- Reliable cgroup peak was 118.48 MiB; summed per-process historical HWM was 205.84 MiB and must not be interpreted as simultaneous resident memory.

## Validation gates

- Jobs 1087, 1088, and 1089 finished `COMPLETED` with exit `0:0`.
- Both exact trace algorithms agreed for all 32 group elements.
- All sector projections agreed; registered N=10 regression and registered N=11 diagonal reference passed.
- The independent validator returned `PASS` for every run.
- `SUCCESS`, artifact manifests, external SHA-256 manifests, resource telemetry, and resource summaries exist and were rechecked.
- No swap, OOM, or 16 GiB memory-guard event occurred.

## Interpretation and next gate

The optimized census is cluster-ready and benefits strongly from eight-process parallelism. This result does not validate N=11 basis materialization, Hamiltonian assembly, or eigensolution. The largest N=11 pair (528,363,490 states) is close to the configured review threshold, so the next safe computation should be a bounded basis/assembly pilot with the same cgroup telemetry and an explicit memory-abort gate before any broad ED campaign.

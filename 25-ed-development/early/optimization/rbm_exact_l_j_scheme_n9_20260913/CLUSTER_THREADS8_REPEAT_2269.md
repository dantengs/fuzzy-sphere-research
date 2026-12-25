# cluster-example Julia-8 exact-L N=9 completion receipt

Date: 2026-09-14

## Submission

- Slurm job: `2269`
- Immediate state: `PENDING (Priority)`; final state: completed PASS
- Implementation commit: `b4f08d4a922feb67efcf4d4eb06dd5c1e65c33e5`
- Requested resources: one task, eight physical cores, 64 GiB, four hours
- Effective configuration: Julia/BLAS/OMP `8/1/1`
- Solve schedule: four snapshots plus one independent query as five outer
  Julia tasks; BlockLazy matrix-vector actions remain serial
- Affinity: `JULIA_EXCLUSIVE=0`, `srun --cpu-bind=cores`

Exactly one `sbatch` was issued. Job 2257 and its deployment/result namespace
were not modified, overwritten, or cancelled.  The completed result was later
audited read-only; result/control hashes pass and stderr is empty.

## Paths

- Deployment: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/dqcp_exactl_rbm_ec_n9_20260914_threads8_v1`
- Result: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp_exactl_rbm_ec_n9_20260914_threads8_v1`
- Stdout: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp-exactl-n9-t8_2269.out`
- Stderr: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp-exactl-n9-t8_2269.err`

## Preflight evidence

- Remote `bash -n`: PASS
- Julia runtime: 1.10.12, eight Julia threads, one BLAS thread
- Linux process CPU clock: finite
- Project, Manifest, depot, and Julia executable: PASS
- Uploaded files matched local SHA-256 byte-for-byte
- `scontrol`: partition `normal`, `CPUs/Task=8`,
  `ReqTRES=cpu=8,mem=64G,node=1`, `TimeLimit=04:00:00`, `Requeue=0`

Principal hashes:

- wrapper: `e44c568a59bc2e02977c5a7cf60d44cb95eb7db1ee101a53671891429e24c89b`
- runner: `5a0317f34ff2644be1b0ba96234fd0a55ce1e29961ed46e8e8b0f49b4a1c329c`
- FourTowerDQCP: `ea7236c002cd46ef136e128ee9bc27d6ef4ae1e6912b62a4be946b4725ac03b7`
- FourTowerCD8: `fbf3f31b2d5afedc543d3997d5faa6771fb3a07ad2764030070b708e3a495f54`
- Project: `906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514`
- Manifest: `228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d`

The wrapper's environment receipt retains the older physics-source
`source_base_commit=bd5bcc5`; the implementation commit above and deployed
file hashes identify the Julia-8 source unambiguously.

## Completed result

| Quantity | Value |
|---|---:|
| backend build | 204.381 s |
| five-solve concurrent phase | 88.716 s |
| summed solve walls | 429.085 s |
| phase process CPU / wall | 4.491 |
| total workload wall | 333.629 s |
| runner wall | 358.481 s |
| process CPU | 670.100 s |
| process `Sys.maxrss()` | 7,677,186,048 B = 7.150 GiB |

The serial job 2257 used 639.919 s runner wall, 367.900 s summed exact-solve
wall, 636.919 s process CPU, and 3.272 GiB peak RSS on the same node and source
hashes.  Thus the isolated pilot gives 1.785x runner and 4.147x exact-phase
speedup at a 2.185x RSS ratio.  This is a single-pair pilot, not a statistical
or linear-scaling claim.  Eight CPUs were requested although only five outer
solve tasks exist; the later bounded-concurrency campaign corrects that waste.

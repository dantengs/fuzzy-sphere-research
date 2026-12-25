# ResearchCluster wave 2 state — 2026-09-04

## Authorized change

User explicitly requested implementation of the parallel plan. Reuse all completed
data, do not restart the running Spectrum task, and exclude example-node-384-4.
No sudo, system configuration, permission changes, or old-directory moves.

## Completed preflight

- All 12 entries in batch01_deployment.sha256 verified against remote files.
- Existing common helper check_passed_root passed for OPE 5 and 6, including
  matching SUCCESS/VALIDATED markers, exit 0/PASS, identity/source pins,
  complete manifest membership, and full output SHA-256 verification.
- Both preceding OPE sectors have 50 validated states, basis dimension
  36,326,666 and residual acceptance limit 5e-7.
- Sampled compute-step peak RSS: OPE 5 = 161050192 KiB;
  OPE 6 = 161313324 KiB (approximately 154 GiB each).
- NFS reported 2.2 TiB available; target sector 7/8 run roots were absent;
  user queue contained only Spectrum 20 before submission.
- Both sbatch --test-only calls passed. IDs 66/67 were test-only, not jobs to monitor.
- Initial deployment check used the wrong working directory and failed without
  mutation. Rerun from the job root passed all entries before submission.

## Actual submission receipt

Both jobs submitted and started at 2026-09-04 19:28:06 Asia/Shanghai.

| Sector | Job | Node | Run root suffix |
|---|---|---|---|
| OPE 7 | 68 | example-node-384-0 | clusterseu_prod_20260904_batch01_ope_s7 |
| OPE 8 | 69 | example-node-384-1 | clusterseu_prod_20260904_batch01_ope_s8 |

Run root parent: /scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/results

Existing unchanged template:
/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260904_ope.slurm.sh

Exported SECTOR, unique RUN_ROOT, and GATE5_ROOT/GATE6_ROOT pointing to the
validated batch01 OPE 5/6 roots. No mutual Slurm dependency. Each job requests
one exclusive AMD node, 256 physical cores, threads-per-core=1, 260G RAM and
12 hours; solver uses 48 OpenMP workers with thread binding and BLAS/Julia=1.
Every submission explicitly excludes example-node-384-4.

## Current scope and remaining work

At 19:28:36 both jobs were RUNNING on distinct AMD nodes, initially performing
pre-solver checks. Spectrum 20, job 63, continued on Intel without interruption.
Spectrum 1–19 and OPE 1–6 reuse prior completed outputs. Do not resubmit any of
these tasks. AMD 2/3 remain available; AMD 4 is excluded for the user (not a
system-wide reservation). No independent missing spectrum sectors remain to
launch. Merge/Atlas have not been submitted by this action.

At 19:36:53 both compute steps (68.2 and 69.2) had started after full predecessor
verification. Each showed Cpus_allowed_list=0-255, Mems_allowed_list=0-1, and
numeric compute-step RSS. Startup verification took approximately 9 minutes
because each compute node reread the two large predecessor state files over NFS.
Read-only overlapping diagnostic steps account for step IDs 0 and 1; production
records its actual compute step dynamically, so its validation is unaffected.
Direct SSH to compute nodes was denied; no access settings were changed. One
read-only diagnostic fell back from the unavailable home directory to /tmp;
production uses the explicitly configured shared project working directory.

At 19:37:39 both solver logs explicitly reported blocked OPE stage=sector,
N=10, states=50, threads=48, followed by Counting configurations start with
48 threads. Compute steps 68.2/69.2 each accumulated approximately 27 minutes
of CPU time during the first minute, confirming active parallel computation.
Job 63 continued RUNNING on Intel. Deployment acceptance is complete.

Next check: use
durable exit/validation/hash evidence to establish completion; disappearance
from squeue alone is not completion evidence. Do not automatically retry failed
jobs into existing output roots. No new background automation was created.

Files changed: this new local checkpoint only. Remote scripts and historical
data were unchanged; Slurm jobs create their own new result files normally.

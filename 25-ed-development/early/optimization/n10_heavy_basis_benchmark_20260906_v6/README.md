# DQCP N=10 heavy basis benchmark v6

V6 supersedes the preserved v4/v5 deployments. Probe 524 failed before
numerical work because `setsid` is absent on the compute image; probe 525 then
showed that this Slurm build calls `execve` without PATH lookup for task
payloads. V6 therefore uses the known shebang interpreter `/bin/bash` by
absolute path. The package is immutable and is
never a writer: `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v6`.
Results and deployment control are separate fixed roots under `results/` and
`controls/`.  Only a compute-node probe followed by a separately authorized
single48 basis job is supported; cache/128/256/dual modes do not exist.

The fingerprint is stable scientific evidence only. It hashes all defined
`cfs.conf` and `grsz` bytes and only active Basis records. For group
`I=1:dim` and `k=1:grsz[I]`, it verifies
`cfgr[grel[k,I]]==I` before hashing the active relation and
`cffac[grel[k,I]]`. A bit-vector proves exact coverage and prevents duplicate
relations. Projected-out configurations must have `cfgr==-1`; their undefined
`cffac` storage is never read. The digest explicitly requires little-endian
storage and excludes runtime paths, cgroups, timestamps, and process identity.

The two N=10 builds run sequentially in separate `build1/` and `build2/`
writer roots. Each Slurm payload reports its own PID, process group, and exact
step cgroup before a barrier releases FuzzifiED. Each has an independent
330-GiB guard inside a 350-GiB allocation. The fingerprints must match exactly;
the final marker remains a benchmark diagnostic, never a cache or scientific
publication marker.

V6 lets Slurm launch `/bin/bash` directly and requires the task payload to prove
`PID==PGID` before the guard starts. If this cluster does not assign an isolated
process group to the task, the probe fails closed and no basis job is allowed.

Submission is intentionally two-stage. Run `preflight_submit_20260906_v6.sh`
with `--mode=submit-probe` and the exact acknowledgement, inspect the completed
probe receipt, then call `--mode=submit-basis --probe-job=ID` separately. The
second command fails closed unless the controller still reports the probe as
`COMPLETED`, `ExitCode=0:0`, on the fixed node.

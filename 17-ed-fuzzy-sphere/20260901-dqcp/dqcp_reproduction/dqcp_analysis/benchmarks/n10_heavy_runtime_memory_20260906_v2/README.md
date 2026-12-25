# N=10 heavy runtime/memory benchmark — 20260906 v2

This is a new, isolated benchmark package.  It does not edit, source, publish
to, or otherwise mutate any production result tree or the immutable v1
package.  All Slurm wrappers are inert specifications; this recovery package
does not queue any 128- or 256-core work.

## Mandatory compute-node probe

Before any benchmark profile is considered, run the deployed
`slurm_cgroup_probe_20260906_v2.sh` through the site's normal operator process.
It requests one AMD CPU and 1 GiB, excludes `example-node-384-4`, and fails unless
its host is one of `example-node-384-0` through `example-node-384-3`.  A passing probe
writes a fresh `probes/$SLURM_JOB_ID` directory containing:

- `host.txt`, `environment.txt`, and `runtime_preflight.txt`;
- `exit_status.txt`, `elapsed_seconds.txt`, `peak_bytes.txt`, and
  `cgroup_memory.tsv`;
- cgroup and process-group identity evidence; and
- `PROBE_PASS` only after the runtime, cgroup, and zero-exit gates pass.

The probe explicitly exports the only allowed runtime environment:

```text
JULIA_DEPOT_PATH=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
JULIA_PKG_PRECOMPILE_AUTO=0
```

It validates, on the compute node, `VERSION == v"1.10.12"` and
`Base.pkgversion(FuzzifiED) == v"1.3.0"`.  The benchmark runner applies the
same exports and preflight before every benchmark Julia entry point; the
preflight output is preserved as `runtime_preflight.txt` in each run.

## Isolation and memory gates

`DQCP_BENCH_ROOT` must be a new, non-symlink tree under `benchmarks` with exact
basename `dqcp_n10_heavy_runtime_memory_20260906_v2`.  Runs are created only
under its `runs` directory.  Result or production-looking paths, existing run
directories, non-Slurm execution, wrong resources, wrong CPU model, the
reserved node, and unregistered shards all fail closed.

Memory admission remains: PASS at or below 330 GiB, AMBER above 330 GiB through
340 GiB, and HARD_ABORT above 340 GiB.  Any swap or OOM event is a HOLD.  The
cgroup guard only signals the separately verified benchmark process group.

`single48`, `single128`, `single256`, and `dual128` specifications remain as
versioned, non-executing definitions inherited for a later approved campaign.
They are not authorized for submission by this package-recovery task.

## Reproducibility verification

`PROVENANCE.tsv` binds this recovery package to the reviewed v1 source package,
its deterministic top-level source-manifest digest, the v2 creation time, exact
Julia/FuzzifiED runtime, resource requests, submission scope, and memory gates.
The source digest is the SHA-256 of the lexicographically sorted 15-line v1
top-level manifest in the form `sha256  filename`, terminated by a newline.

`PACKAGE_MANIFEST.sha256` records SHA-256 digests using package-relative paths,
so it is portable across deployment locations.  After copying the reviewed
package, run `bash verify_package_20260906_v2.sh` from any location.  It changes
to the package directory and verifies every signed file without relying on a
mutable local absolute path.  Recreate the manifest only from a reviewed
package revision; do not alter it on a compute node.

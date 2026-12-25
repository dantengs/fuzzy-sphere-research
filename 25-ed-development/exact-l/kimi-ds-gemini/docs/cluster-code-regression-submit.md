# cluster-example code regression job

[`cluster/code_regression.sbatch`](../cluster/code_regression.sbatch) runs both Julia suites (`test/runtests.jl` and `test/runtests_robust.jl`) plus the independent Python unittest suite on cluster-example. It does not launch the physical N=8 pipeline or submit any jobs. The Julia suites include N=8 pipeline source files for cache-contract tests; those tests exercise helper behavior and do not request an N=8 spectrum. The isolated stage includes the q11 Slurm wrapper and its submission record because the q11 static contract reads both files. The Python suite injects fake Slurm and RSS telemetry.

## Isolated source and output

Before testing, the wrapper runs the shared N=8 deployment identity verifier. It checks the frozen identity, recomputes the complete source manifest, validates each source SHA-256, and records the deployment ID, manifest digest, and base commit in the run output.

Pass an immutable deployment directory and an output base outside that deployment. Inside the job, the wrapper copies `Project.toml`, `Manifest.toml`, `test/`, `scripts/`, `experiments/`, `models/`, `packages/`, and `cluster/` into a new job-specific `source/` directory, then adds the three N=8 wrappers and the q00, q11, and code-regression Markdown records read by the static contract. It verifies all staged file hashes against the deployment. Julia runs with the staged project and manifest; the Python unittests import the staged cluster modules. This preserves relative includes and local path dependencies while keeping generated output, including `results/o5_conformal.toml`, inside the unique job directory rather than the deployment.

The wrapper rejects output paths inside the deployment, requires a numeric Slurm job ID and exactly eight allocated CPUs, and checks the Slurm cluster identity. `cluster-example` is the SSH alias and canonical project marker; the authoritative Slurm `ClusterName` is `BootstrapCluster`, whose environment value is `bootstrapcluster`. The wrapper requires the Slurm-provided `SLURM_CLUSTER_NAME` to be nonempty and to match the `scontrol` result case-insensitively, then leaves that runtime variable unchanged. It separately sets `N8_CLUSTER_NAME=cluster-example` and captures the `scontrol` value in `N8_SLURM_CONFIG_CLUSTER`. It rejects using the canonical alias as a Slurm name, unknown names, and conflicts. It fixes Julia at `/cluster/releases/current/software/julia/1.11.7/bin/julia`, sets Julia threads to the allocation, pins BLAS/OpenMP/MKL to one thread, and runs the process through `cluster/measure.py --bind-physical`. A missing dependency, cluster mismatch, source-copy mismatch, or failing test returns a nonzero job status. The `srun` status passes through `measure.py`, `tee`, and `pipefail` to Slurm.

## Resources

The request is one task with 8 physical CPUs, 16 GiB, and a four-hour limit on `normal`. The project's normal test command uses four Julia threads in `README.md`（原路径 `../README.md`）; eight allocated CPUs leave room for threaded contract tests. The repository's generic cluster-example submission defaults use 8 CPUs and 16 GiB in `docs/raw-submit.md`（原路径 `raw-submit.md`）. Earlier code suites completed in 45.8 seconds for 153 checks (`docs/implementation-report.md`（原路径 `implementation-report.md`）) and 62.1 seconds for 644 robust checks ([`docs/INDEPENDENT_RED_TEAM_AUDIT_REPORT_AGENT_E.md`](INDEPENDENT_RED_TEAM_AUDIT_REPORT_AGENT_E.md)); the Python fake-Slurm suite is a small unit test. Those are historical runtimes, not a measurement of this worktree; 16 GiB and four hours are conservative starting requests, not claimed measured peaks. Use each step's `resources.json` and `samples.csv` to revise later requests.

## Submit on cluster-example

Use the actual read-only deployment and a writable results location on cluster-example:

```bash
DEPLOY=/cluster/path/to/frozen-deployment
OUTPUT_BASE=/nfs/work/path/to/code-regression
mkdir -p "$OUTPUT_BASE/scheduler"
cd "$OUTPUT_BASE/scheduler"
sbatch "$DEPLOY/cluster/code_regression.sbatch" "$DEPLOY" "$OUTPUT_BASE"
```

Each run creates `OUTPUT_BASE/code_regression_JOBID_TIMESTAMP/`. It contains the deployment and staged source SHA-256 lists, `deployment_identity_check.log`, `status.tsv`, host/job metadata including the deployment ID and manifest digest, `logs/runtests.log`, `logs/runtests_robust.log`, `logs/python_contracts.log`, separate telemetry under `telemetry/runtests/`, `telemetry/runtests_robust/`, and `telemetry/python_contracts/`, the isolated source tree, and test-generated files under `source/results/`. Slurm's `%j` stdout/stderr files are written in the submission directory. A zero exit means all three code test processes completed successfully; it is not an N=8 physical comparison result.

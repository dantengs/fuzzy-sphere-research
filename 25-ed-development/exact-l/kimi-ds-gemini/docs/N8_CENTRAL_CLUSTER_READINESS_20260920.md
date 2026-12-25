# N=8 cluster-example readiness snapshot — 2026-09-20

This is a read-only cluster and submission-path review for the N=8 recovery handoff. It records live state observed at 2026-09-20 06:59:14 UTC and the subsequent central-a deployment path supplied by the main agent. This task did not create remote directories, deploy files, submit or cancel jobs, or run Julia tests. The main agent later submitted code gate 2576; its validation state is recorded below.

## Instructions and local state

No applicable AGENTS.md was found in kimi-ds-gemini or its parent directories. The reviewed local files were:

- docs/N8_DQCP_恢复方案与新代码复审_20260920_GPT.md, section 11
- docs/cluster-code-regression-submit.md
- docs/n8-q00-cluster-example-submit.md
- docs/n8-q11-cluster-example-submit.md
- docs/raw-submit.md
- docs/N8_DQCP_CLUSTERSEU_RECOVERY_LOG_20260920.md
- cluster/code_regression.sbatch
- cluster_n8/n8_q00_raw240.sbatch
- cluster_n8/n8_q00_atlas.sbatch
- cluster_n8/n8_q11_two_stage.sbatch
- cluster_n8/deployment_identity.sh and the N=8 identity/runner contract tests

The working tree contains extensive pre-existing uncommitted changes. This report was added as a new file and does not alter them.

## Live cluster-example state

The Slurm configuration reports ClusterName=bootstrapcluster. The active queue snapshot showed:

| Job | State and placement | Allocation |
|---|---|---|
| 2469, SimBootJob | RUNNING on example-node-384-0, long | 512 CPUs, 350G; the node was fully allocated |
| 2576, fs-code-regression | RUNNING on example-node-256-0, normal | 8 CPUs/task, 16G, 4h; ExcNodeList=example-node-384-0 |

At that snapshot, the remaining ten nodes were idle. Do not touch job 2469. The main agent's submission for 2576 supplied the exclusion on the sbatch command line; the script itself has no exclusion directive.

The repository's previous r14 deployment exists at:

    /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-r14

It is read-only. At the read-only path check, the proposed r15 path did not exist. The main agent subsequently uploaded and froze the candidate at:

    /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-a

The central-a directory was read-only when checked. Its archive was present at /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/central-a.tar.gz. The main agent verified the deployment identity, source manifest digest a3a4b6a2446eab418f37fa29b4b1e1ffc4a2f8e8225d157b01597252a32848a, and 158 source files.

## Julia and baseline availability

The cluster executable /cluster/releases/current/software/julia/1.11.7/bin/julia exists and reports Julia 1.11.7. The shared depot /nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot exists. The candidate deployment does not contain its own depot, but the code gate sets its job-local depot first and the shared depot afterward. This review did not instantiate packages or run Julia.

The fixed N=8 inputs exist remotely and are read-only. File hashes match the submission records:

| Input | Path | SHA-256 |
|---|---|---|
| raw240 CSV | /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv | 2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838 |
| Atlas multiplet membership | /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/atlas_v6_nm8_pre_kimi_20260920_gpt/physical_multiplet_membership.csv | 3c8be9a1694cb4d8ba48ab137f70f3bef653400486bd81c0767aa39d1903888b |
| Atlas sector states | /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/atlas_v6_nm8_pre_kimi_20260920_gpt/spectrum_sector_states.csv | 607f5da87e622d83639a1e58e81afe6432135e7aeb833269623130b9edbdd1f0 |
| Atlas normalized spectrum | /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/atlas_v6_nm8_pre_kimi_20260920_gpt/spectrum_normalized.csv | c0ad89b130be3ab8f81bb7b62c7cf843bc00b0cbbe6370cee28164ac9286b353 |

The q11 legacy snapshot is:

    /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920

Its Project.toml, Manifest.toml, three Julia source inputs, and source_manifest.sha256 matched the submission record:

| q11 legacy input | SHA-256 |
|---|---|
| Project.toml | 906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514 |
| Manifest.toml | 228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d |
| dqcp_k_projection/dqcp_k_projection.jl | 93b82e44e3535d79b84d499df170dbf30f9bb0fe889f8d07afd970ea4256eecf |
| dqcp_analysis/so5_dqcp_ope_block.jl | f0304316f710da8f5462747f9ff4df056d1e19a9e3604bac3d2c6d1b5e0e4038 |
| dqcp_analysis/so5_dqcp_ope.jl | d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f |
| source_manifest.sha256 | 28bbd14c40e6ade13b56c48b0fd1740ad2c5bafeac66d6da3bcbefd1149869d0 |

The q11 snapshot directory is mode 555; the raw240 and Atlas baseline directories are also mode 555. The read-only scan found no symlinks or write-permission entries in these three baseline trees. The result directory /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-a exists and is writable.

## Code-gate script review

cluster/code_regression.sbatch requests one task, 8 CPUs, 16G, and 4h on normal. It verifies Slurm's actual cluster name and runtime identity, sources the deployment identity helper, recomputes the full frozen source manifest, and checks read-only and symlink conditions before testing. It stages Project.toml, Manifest.toml, the main source/test trees, the three N=8 wrappers, and the three submit documents into a job-specific source tree. Staged files are hash-compared with their deployment counterparts. Julia main, Julia robust, and Python FakeSlurm/RSS-contract suites run as separate measured steps with status records and failure propagation.

The stage intentionally does not copy cluster_n8/deployment_identity.sh. The code gate executes it directly from the frozen deployment before building the stage, and the full deployment identity inventory covers the complete cluster_n8 tree, including that helper. The staged Julia contracts do not read that shell helper: they include experiments/n8_cluster_identity.jl and inspect the staged N=8 wrappers, runners, and documents. Its omission therefore does not make the existing stage tests fail or leave the deployment identity check unexecuted.

The q00 wrappers request 8 CPUs/64G/12h and 8 CPUs/128G/1 day on normal. The q11 wrapper requests 8 CPUs/128G/2 days on long. Each uses one task, disables SMT allocation, sets Julia threads from the actual allocation, limits BLAS/OpenMP/MKL to one thread, and measures a core-bound srun. These are conservative resource requests from the submit notes, not measured peaks or runtime predictions. The live idle nodes have sufficient listed memory for these requests.

None of the four reviewed sbatch files embeds --exclude=example-node-384-0. Future physical submissions must pass that exclusion explicitly on the sbatch command line and recheck current Slurm state immediately before submission. Submission stdout/stderr should be placed in each unique OUTPUT_BASE/scheduler directory. Every OUTPUT_BASE must remain outside both the frozen deployment and its read-only baseline.

The main agent later reported that candidate central-a's Julia main suite had one L2 assertion failure and the robust suite was still running. The reported nonzero-support reference text for the assertion was truncated, so this readiness review does not infer its cause. Candidate central-a is therefore not a passing code-gate candidate. Do not release any physical N=8 run from central-a on that evidence. Continue from the test-only-adjusted frozen candidate only after all three stages, final job status, and deployment/stage hash comparison pass.

## Physical-gate command pattern

The following is a prepared command pattern, not a command executed by this review. Run it only after all code-gate stages pass on the exact immutable deployment assigned to DEPLOY. Replace DEPLOY with that verified deployment path; do not point it at central-a while its code gate is failing. The output roots below use the already verified writable runs/n8-central-a directory and create separate timestamped outputs. Pass --exclude because the wrappers do not encode the protected-node rule.

~~~bash
set -euo pipefail
DEPLOY=/absolute/path/to/the-immutable-deployment-that-passed-codegate
RESULTS_ROOT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-a
LEGACY240=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/raw240_n8_pre_kimi_20260920_gpt/n8_spectrum_sector_states.csv
ATLAS_DIR=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/atlas_v6_nm8_pre_kimi_20260920_gpt
LEGACY_ROOT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920
STAMP=$(date -u +%Y%m%dT%H%M%SZ)

RAW_OUT="$RESULTS_ROOT/q00_raw240_$STAMP"
mkdir -p "$RAW_OUT/scheduler"
(cd "$RAW_OUT/scheduler" && sbatch --parsable --exclude=example-node-384-0 \
  "$DEPLOY/cluster_n8/n8_q00_raw240.sbatch" "$DEPLOY" "$LEGACY240" "$RAW_OUT")

ATLAS_OUT="$RESULTS_ROOT/q00_atlas_$STAMP"
mkdir -p "$ATLAS_OUT/scheduler"
(cd "$ATLAS_OUT/scheduler" && sbatch --parsable --exclude=example-node-384-0 \
  "$DEPLOY/cluster_n8/n8_q00_atlas.sbatch" "$DEPLOY" "$ATLAS_DIR" "$ATLAS_OUT")

Q11_OUT="$RESULTS_ROOT/q11_global_$STAMP"
mkdir -p "$Q11_OUT/scheduler"
(cd "$Q11_OUT/scheduler" && sbatch --parsable --exclude=example-node-384-0 \
  "$DEPLOY/cluster_n8/n8_q11_two_stage.sbatch" "$DEPLOY" "$LEGACY_ROOT" "$Q11_OUT")
~~~

Each q00 and q11 result remains a separate scientific gate. Even if all three pass, the documented independent raw-basis L2 action witness remains unmeasured, so full N=8 physical acceptance and N=10 readiness remain blocked.

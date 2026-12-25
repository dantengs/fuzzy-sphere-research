#!/usr/bin/env bash
#SBATCH --job-name=o5_rbm_n6_ar2609_11675_v3
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --exclude=example-node-384-4
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/o5_rbm_n6_20260912T082250Z_v3/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/o5_rbm_n6_20260912T082250Z_v3/slurm-%j.err

set -euo pipefail
umask 077

run_id=o5_rbm_n6_20260912T082250Z_v3
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
deploy_root="$job_root/deployments/$run_id"
result_root="$job_root/results/$run_id"
project_dir="$job_root/project"
depot=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
julia_bin=/cluster/releases/current/software/julia/1.11.7/bin/julia
worker="$deploy_root/o5_n6_multisector_rbm.jl"
expected_project_sha=906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514
expected_manifest_sha=228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d
expected_production_sha=16750f5b91f8ec99a4eabb1e5976a20d427d8b43618c47305c62bfd48218e380
started_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
validation_status=NOT_STARTED

fail() { echo "ERROR: $*" >&2; exit 2; }
hash_file() { sha256sum -- "$1" | awk '{print $1}'; }
check_hash() {
  [[ -f "$1" && ! -L "$1" ]] || fail "missing/non-regular input: $1"
  [[ "$(hash_file "$1")" == "$2" ]] || fail "hash mismatch: $1"
}
record_exit() {
  local rc="$1"
  [[ -d "$result_root" ]] || return 0
  {
    printf 'run_id=%s\n' "$run_id"
    printf 'job_id=%s\n' "$SLURM_JOB_ID"
    printf 'exit_code=%s\n' "$rc"
    printf 'validation_status=%s\n' "$validation_status"
    printf 'started_utc=%s\n' "$started_utc"
    date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
  } > "$result_root/exit.meta.tmp"
  mv -T -- "$result_root/exit.meta.tmp" "$result_root/exit.meta"
}
on_exit() {
  local rc=$?
  trap - EXIT
  set +e
  record_exit "$rc"
  echo "run_id=$run_id exit=$rc validation=$validation_status result_root=$result_root"
  exit "$rc"
}
trap on_exit EXIT

[[ -n "${SLURM_JOB_ID:-}" ]] || fail "must run under Slurm"
[[ "$SLURM_CPUS_PER_TASK" == 32 ]] || fail "expected exactly 32 allocated CPUs"
[[ "$(hostname -s)" != example-node-384-4 ]] || fail "excluded node was allocated"
[[ -d "$deploy_root" && ! -L "$deploy_root" ]] || fail "invalid deployment root"
[[ ! -e "$result_root" && ! -L "$result_root" ]] || fail "result root already exists"
mkdir -- "$result_root"

(cd -- "$deploy_root" && sha256sum --strict -c deployment_manifest.sha256)
check_hash "$project_dir/Project.toml" "$expected_project_sha"
check_hash "$project_dir/Manifest.toml" "$expected_manifest_sha"
check_hash "$deploy_root/o5_vector_scan.jl" "$expected_production_sha"
[[ -x "$julia_bin" ]] || fail "missing fixed Julia runtime"
[[ -d "$depot" ]] || fail "missing depot"

{
  echo "run_id=$run_id"
  echo "source_branch=codex/o5-rbm-pilot"
  echo "job_id=$SLURM_JOB_ID"
  echo "node=$(hostname -s)"
  echo "allocated_cpus=$SLURM_CPUS_PER_TASK"
  echo "deployment_manifest_sha256=$(hash_file "$deploy_root/deployment_manifest.sha256")"
  echo "project_sha256=$(hash_file "$project_dir/Project.toml")"
  echo "manifest_sha256=$(hash_file "$project_dir/Manifest.toml")"
  echo "production_source_sha256=$(hash_file "$deploy_root/o5_vector_scan.jl")"
  echo "worker_sha256=$(hash_file "$worker")"
  echo "started_utc=$started_utc"
} > "$result_root/launch.meta"

export JULIA_DEPOT_PATH="$depot"
export O5_PRODUCTION_SOURCE="$deploy_root/o5_vector_scan.jl"
export JULIA_NUM_THREADS=1
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
export OMP_WAIT_POLICY=PASSIVE

"$julia_bin" --startup-file=no --compiled-modules=no --threads=1 \
  --project="$project_dir" -e '
    using FuzzifiED, LinearAlgebra
    VERSION == v"1.11.7" || error("Julia version mismatch: $(VERSION)")
    Base.pkgversion(FuzzifiED) == v"1.3.0" || error("FuzzifiED version mismatch")
    Threads.nthreads() == 1 || error("Julia thread mismatch")
    BLAS.set_num_threads(1)
    BLAS.get_num_threads() == 1 || error("BLAS thread mismatch")
    println("julia=", VERSION)
    println("fuzzified=", Base.pkgversion(FuzzifiED))
    println("blas_vendor=", BLAS.vendor())
    println("blas_config=", replace(string(BLAS.get_config()), "\n" => " | "))
  ' > "$result_root/runtime_verification.txt" 2>&1

validation_status=COMPUTING
srun --ntasks=1 --cpus-per-task=32 --cpu-bind=cores \
  --output="$result_root/julia_stdout.log" \
  --error="$result_root/julia_stderr.log" \
  "$julia_bin" --startup-file=no --compiled-modules=no --threads=1 \
  --project="$project_dir" "$worker" \
  --mode=cluster --num-th=32 --outdir="$result_root"

validation_status=VALIDATING
grep -F '"run_id":"o5_rbm_n6_20260912T082250Z_v3"' "$result_root/benchmark_summary.json" >/dev/null
grep -F '"validation_pass":true' "$result_root/benchmark_summary.json" >/dev/null
grep -F 'result=cluster_multisector_validation_pass validation_pass=true' "$result_root/julia_stdout.log" >/dev/null

sacct --jobs="$SLURM_JOB_ID" --noheader --parsable2 \
  --format=JobID,JobName,State,ExitCode,Elapsed,AllocCPUS,ReqMem,MaxRSS,MaxVMSize,AveRSS \
  > "$result_root/sacct.txt" 2>&1 || true

artifact_names=(
  sector_manifest.csv raw_component_hermiticity.csv affine_checks.csv
  reduced_sector_summary.csv timing_blocks.csv timing_queries.csv timing_spectra.csv
  holdouts.csv validation_states.csv validation_spectra.csv ground_slopes.csv
  benchmark_summary.json launch.meta runtime_verification.txt
  julia_stdout.log julia_stderr.log sacct.txt
)
for file in "${artifact_names[@]}"; do
  [[ -f "$result_root/$file" && ! -L "$result_root/$file" ]] || fail "missing result artifact: $file"
done
(cd -- "$result_root" && sha256sum -- "${artifact_names[@]}" > artifacts.sha256.tmp)
mv -T -- "$result_root/artifacts.sha256.tmp" "$result_root/artifacts.sha256"
(cd -- "$result_root" && sha256sum --strict -c artifacts.sha256)
validation_status=PASS
record_exit 0
exit_manifest_sha="$(hash_file "$result_root/artifacts.sha256")"
{
  echo "run_id=$run_id"
  echo "job_id=$SLURM_JOB_ID"
  echo "validation_status=PASS"
  echo "artifact_manifest_sha256=$exit_manifest_sha"
} > "$result_root/SUCCESS.tmp"
mv -T -- "$result_root/SUCCESS.tmp" "$result_root/SUCCESS"

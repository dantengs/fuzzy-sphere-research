#!/usr/bin/env bash
# Matched-resource N=9 scaling run.  Submit c1/c2/c4/c5 as independent jobs;
# cpus-per-task must equal the configured outer eigensolve concurrency.
#
# Example (from the deployment directory):
#   sbatch --cpus-per-task=2 --mem=8G \
#     --export=ALL,DQCP_VARIANT=c2,DQCP_REPLICATE=r1,DQCP_MAX_CONCURRENT_SOLVES=2,DQCP_IMPLEMENTATION_COMMIT=<commit> \
#     clusterseu_exact_l_n9_scaling.slurm.sh
#
# The four variants are intentionally separate Slurm jobs so an idle cluster
# can schedule them on different nodes without oversubscribing one process.
#SBATCH --job-name=dqcp-exactl-n9-scale
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --time=04:00:00
#SBATCH --exclude=example-node-384-4
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/%x_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/%x_%j.err
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail
umask 077

: "${DQCP_VARIANT:?set DQCP_VARIANT to c1, c2, c4, or c5}"
: "${DQCP_REPLICATE:?set DQCP_REPLICATE to r1, r2, or r3}"
: "${DQCP_MAX_CONCURRENT_SOLVES:?set the outer solve concurrency}"
: "${DQCP_IMPLEMENTATION_COMMIT:?set the immutable source commit}"
: "${SLURM_JOB_ID:?missing Slurm job id}"
: "${SLURM_CPUS_PER_TASK:?missing Slurm CPU allocation}"

case "${DQCP_VARIANT}" in
  c1) readonly EXPECTED_CONCURRENCY=1 ;;
  c2) readonly EXPECTED_CONCURRENCY=2 ;;
  c4) readonly EXPECTED_CONCURRENCY=4 ;;
  c5) readonly EXPECTED_CONCURRENCY=5 ;;
  *) echo "unsupported DQCP_VARIANT=${DQCP_VARIANT}" >&2; exit 2 ;;
esac
case "${DQCP_REPLICATE}" in
  r1|r2|r3) ;;
  *) echo "unsupported DQCP_REPLICATE=${DQCP_REPLICATE}" >&2; exit 2 ;;
esac

test "${DQCP_MAX_CONCURRENT_SOLVES}" -eq "${EXPECTED_CONCURRENCY}"
test "${SLURM_CPUS_PER_TASK}" -eq "${EXPECTED_CONCURRENCY}"

readonly CAMPAIGN=dqcp_exactl_n9_scaling_20260914_v1
readonly NAMESPACE="${CAMPAIGN}_${DQCP_VARIANT}_${DQCP_REPLICATE}"
readonly DEPLOYMENT="/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/${CAMPAIGN}"
readonly RBM_DIR="${DEPLOYMENT}/rbm"
readonly BACKEND_DIR="${DEPLOYMENT}/exact_l_backend"
readonly PROJECT=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
readonly JULIA=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia
readonly DEPOT=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
readonly OUTDIR="/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/${NAMESPACE}"
readonly KNOWN_ENERGIES=12.48294773182338,14.903393854580436,17.220290692214462,18.754347198546654
readonly SOLVE_MODE="$([[ "${EXPECTED_CONCURRENCY}" -eq 1 ]] && echo serial || echo threads)"

readonly CONTROL="${OUTDIR}.control.sha256"
readonly TIME_REPORT="${OUTDIR}.time-v.txt"
readonly ENVIRONMENT_REPORT="${OUTDIR}.environment.txt"
readonly SCONTROL_REPORT="${OUTDIR}.scontrol.txt"
readonly SSTAT_REPORT="${OUTDIR}.sstat.txt"
readonly SACCT_REPORT="${OUTDIR}.sacct.txt"

test -x "${JULIA}"
test -d "${DEPOT}"
test -f "${PROJECT}/Project.toml"
test -f "${PROJECT}/Manifest.toml"
test -f "${RBM_DIR}/exact_l_n9_minimal_ec.jl"
test -f "${RBM_DIR}/FourTowerCompactRBMAdapter.jl"
test -f "${RBM_DIR}/FourTowerRBMAdapter.jl"
test -f "${RBM_DIR}/RBMCore.jl"
test -f "${BACKEND_DIR}/FourTowerDQCP.jl"
test -f "${BACKEND_DIR}/FourTowerCD8.jl"
test -f "${BACKEND_DIR}/CD8_STATUS.md"
test ! -e "${OUTDIR}"
test ! -e "${CONTROL}"
test ! -e "${TIME_REPORT}"
test ! -e "${ENVIRONMENT_REPORT}"
test ! -e "${SCONTROL_REPORT}"
test ! -e "${SSTAT_REPORT}"
test ! -e "${SACCT_REPORT}"

sha256sum \
  "${DEPLOYMENT}/clusterseu_exact_l_n9_scaling.slurm.sh" \
  "${RBM_DIR}/exact_l_n9_minimal_ec.jl" \
  "${RBM_DIR}/FourTowerCompactRBMAdapter.jl" \
  "${RBM_DIR}/FourTowerRBMAdapter.jl" \
  "${RBM_DIR}/RBMCore.jl" \
  "${BACKEND_DIR}/FourTowerDQCP.jl" \
  "${BACKEND_DIR}/FourTowerCD8.jl" \
  "${BACKEND_DIR}/CD8_STATUS.md" \
  "${PROJECT}/Project.toml" \
  "${PROJECT}/Manifest.toml" > "${CONTROL}"

{
  echo "branch=codex/dqcp-fuzzy-sphere-extensions-n9-memory"
  echo "source_base_commit=aa4c77de2c14baedab292136149c17bab5582105"
  echo "implementation_commit=${DQCP_IMPLEMENTATION_COMMIT}"
  echo "campaign=${CAMPAIGN}"
  echo "variant=${DQCP_VARIANT}"
  echo "replicate=${DQCP_REPLICATE}"
  echo "slurm_job_id=${SLURM_JOB_ID}"
  echo "slurm_partition=${SLURM_JOB_PARTITION:-unknown}"
  echo "allocated_cpus=${SLURM_CPUS_PER_TASK}"
  echo "effective_julia_threads=${EXPECTED_CONCURRENCY}"
  echo "effective_blas_threads=1"
  echo "effective_omp_threads=1"
  echo "solve_mode=${SOLVE_MODE}"
  echo "max_concurrent_solves=${EXPECTED_CONCURRENCY}"
  echo "parallelism_note=Independent variants run as separate jobs; within a job outer eigensolve concurrency equals allocated CPUs."
  hostname
  uname -srm
  "${JULIA}" --version
} > "${ENVIRONMENT_REPORT}"

scontrol show job "${SLURM_JOB_ID}" > "${SCONTROL_REPORT}" 2>&1 || true

export JULIA_DEPOT_PATH="${DEPOT}"
export JULIA_NUM_THREADS="${EXPECTED_CONCURRENCY}"
export JULIA_EXCLUSIVE=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1

RUN=(
  "${JULIA}" --startup-file=no --compiled-modules=no
  "--threads=${EXPECTED_CONCURRENCY}" --project="${PROJECT}"
  "${RBM_DIR}/exact_l_n9_minimal_ec.jl"
  "--known-energies=${KNOWN_ENERGIES}"
  "--solve-mode=${SOLVE_MODE}"
  "--max-concurrent-solves=${EXPECTED_CONCURRENCY}"
  "--outdir=${OUTDIR}"
)

if [[ -x /usr/bin/time ]]; then
  srun --cpu-bind=cores --cpus-per-task="${EXPECTED_CONCURRENCY}" \
    /usr/bin/time -v -o "${TIME_REPORT}" "${RUN[@]}"
else
  printf '%s\n' \
    'GNU /usr/bin/time is unavailable on this compute node.' \
    'Retain the Linux process clock and Sys.maxrss in summary.toml.' \
    > "${TIME_REPORT}"
  srun --cpu-bind=cores --cpus-per-task="${EXPECTED_CONCURRENCY}" "${RUN[@]}"
fi

test -s "${OUTDIR}/summary.toml"
test -s "${OUTDIR}/snapshots.csv"
test -s "${OUTDIR}/query.csv"
test -s "${OUTDIR}/ground_query.csv"
grep -q '^schema_version = "exact-l-n9-compact-rbm-ec-v6"$' "${OUTDIR}/summary.toml"
grep -q "^julia_threads = ${EXPECTED_CONCURRENCY}$" "${OUTDIR}/summary.toml"
grep -q '^blas_threads = 1$' "${OUTDIR}/summary.toml"
grep -q "^mode = \"${SOLVE_MODE}\"$" "${OUTDIR}/summary.toml"
grep -q "^configured_max_concurrent_tasks = ${EXPECTED_CONCURRENCY}$" "${OUTDIR}/summary.toml"
grep -q '^known_tuned_four_state_spectrum = true$' "${OUTDIR}/summary.toml"
grep -q '^physics_pass = true$' "${OUTDIR}/summary.toml"

(
  cd "${OUTDIR}"
  sha256sum summary.toml snapshots.csv query.csv ground_query.csv > SHA256SUMS
  sha256sum -c SHA256SUMS
)

if command -v sstat >/dev/null 2>&1; then
  # `.0` is the Julia `srun` step.  Querying `.batch` records only the small
  # wrapper shell and substantially understates the numerical process RSS.
  sstat -j "${SLURM_JOB_ID}.0" \
    --format=JobID,AveCPU,MaxRSS,MaxVMSize -P > "${SSTAT_REPORT}" 2>&1 || true
else
  echo "sstat unavailable" > "${SSTAT_REPORT}"
fi

if command -v sacct >/dev/null 2>&1; then
  sacct -j "${SLURM_JOB_ID}" \
    --format=JobID,JobName,Partition,AllocCPUS,ReqMem,Elapsed,TotalCPU,MaxRSS,State,ExitCode \
    -P > "${SACCT_REPORT}" 2>&1 || true
else
  echo "sacct unavailable" > "${SACCT_REPORT}"
fi

echo "PASS variant=${DQCP_VARIANT} replicate=${DQCP_REPLICATE} concurrency=${EXPECTED_CONCURRENCY} result=${OUTDIR}"

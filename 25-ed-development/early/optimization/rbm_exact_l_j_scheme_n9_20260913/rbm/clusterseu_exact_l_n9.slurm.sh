#!/usr/bin/env bash
# Isolated cluster-example repeat of the complete compact exact-L N=9 workflow.
# Eight cores are allocated as requested, while the currently serial backend
# runs with one Julia thread and one BLAS thread; no parallel speedup is claimed.
#SBATCH --job-name=dqcp-exactl-n9
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --exclude=example-node-384-4
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/%x_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/%x_%j.err
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail
umask 077

readonly DEPLOYMENT=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/dqcp_exactl_rbm_ec_n9_20260914_cluster_v1
readonly RBM_DIR="${DEPLOYMENT}/rbm"
readonly BACKEND_DIR="${DEPLOYMENT}/exact_l_backend"
readonly PROJECT=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
readonly JULIA=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia
readonly DEPOT=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
readonly OUTDIR=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/dqcp_exactl_rbm_ec_n9_20260914_cluster_v1
readonly KNOWN_ENERGIES=12.48294773182338,14.903393854580436,17.220290692214462,18.754347198546654

readonly CONTROL="${OUTDIR}.control.sha256"
readonly TIME_REPORT="${OUTDIR}.time-v.txt"
readonly ENVIRONMENT_REPORT="${OUTDIR}.environment.txt"
readonly SCONTROL_REPORT="${OUTDIR}.scontrol.txt"
readonly SSTAT_REPORT="${OUTDIR}.sstat.txt"
readonly SACCT_REPORT="${OUTDIR}.sacct.txt"

: "${SLURM_JOB_ID:?missing Slurm job id}"
: "${SLURM_CPUS_PER_TASK:?missing Slurm CPU allocation}"

test "${SLURM_CPUS_PER_TASK}" -eq 8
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
  "${DEPLOYMENT}/clusterseu_exact_l_n9.slurm.sh" \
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
  echo "source_base_commit=bd5bcc56447aecb2a81685bbec8d00a5e15af88c"
  echo "project_state=rbm-exact-l-n9-v2"
  echo "slurm_job_id=${SLURM_JOB_ID}"
  echo "slurm_partition=${SLURM_JOB_PARTITION:-unknown}"
  echo "allocated_cpus=${SLURM_CPUS_PER_TASK}"
  echo "allocated_memory=64G"
  echo "wall_limit=04:00:00"
  echo "effective_julia_threads=1"
  echo "effective_blas_threads=1"
  echo "effective_omp_threads=1"
  echo "parallelism_note=Eight cores allocated by request; exact-L backend executed serially."
  hostname
  uname -srm
  "${JULIA}" --version
} > "${ENVIRONMENT_REPORT}"

scontrol show job "${SLURM_JOB_ID}" > "${SCONTROL_REPORT}" 2>&1 || true

export JULIA_DEPOT_PATH="${DEPOT}"
export JULIA_NUM_THREADS=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1

if [[ -x /usr/bin/time ]]; then
  srun --cpu-bind=cores --cpus-per-task=8 \
    /usr/bin/time -v -o "${TIME_REPORT}" \
    "${JULIA}" --startup-file=no --compiled-modules=no --threads=1 \
    --project="${PROJECT}" \
    "${RBM_DIR}/exact_l_n9_minimal_ec.jl" \
    --known-energies="${KNOWN_ENERGIES}" \
    --outdir="${OUTDIR}"
else
  printf '%s\n' \
    'GNU /usr/bin/time is unavailable on this compute node.' \
    'Retain the Linux process clock in summary.toml and Slurm live receipts.' \
    > "${TIME_REPORT}"
  srun --cpu-bind=cores --cpus-per-task=8 \
    "${JULIA}" --startup-file=no --compiled-modules=no --threads=1 \
    --project="${PROJECT}" \
    "${RBM_DIR}/exact_l_n9_minimal_ec.jl" \
    --known-energies="${KNOWN_ENERGIES}" \
    --outdir="${OUTDIR}"
fi

test -s "${OUTDIR}/summary.toml"
test -s "${OUTDIR}/snapshots.csv"
test -s "${OUTDIR}/query.csv"
test -s "${OUTDIR}/ground_query.csv"
grep -q '^julia_threads = 1$' "${OUTDIR}/summary.toml"
grep -q '^blas_threads = 1$' "${OUTDIR}/summary.toml"
grep -q '^known_tuned_four_state_spectrum = true$' "${OUTDIR}/summary.toml"
grep -q '^physics_pass = true$' "${OUTDIR}/summary.toml"

(
  cd "${OUTDIR}"
  sha256sum summary.toml snapshots.csv query.csv ground_query.csv > SHA256SUMS
  sha256sum -c SHA256SUMS
)

if command -v sstat >/dev/null 2>&1; then
  sstat -j "${SLURM_JOB_ID}.batch" \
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

echo "PASS result=${OUTDIR} time_report=${TIME_REPORT} source_receipt=${CONTROL}"
echo "Allocated CPUs=${SLURM_CPUS_PER_TASK}; effective Julia/BLAS threads=1/1."

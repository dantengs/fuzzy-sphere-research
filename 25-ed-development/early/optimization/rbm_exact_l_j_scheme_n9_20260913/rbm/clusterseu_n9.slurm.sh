#!/usr/bin/env bash
# Reviewed control only. Do not submit until DQCP_RBM_DIR, DQCP_PROJECT,
# DQCP_KPROJ_SOURCE, JULIA_DEPOT_PATH, and a new DQCP_RBM_OUTDIR are set.
#SBATCH --job-name=dqcp-n9-rbm-ec
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --exclude=example-node-384-4
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail
umask 077

: "${DQCP_RBM_DIR:?absolute deployed RBM directory is required}"
: "${DQCP_PROJECT:?absolute pinned Julia project is required}"
: "${DQCP_KPROJ_SOURCE:?absolute authoritative DQCP source is required}"
: "${DQCP_RBM_OUTDIR:?new absolute output directory is required}"
: "${JULIA_DEPOT_PATH:?readable FuzzifiED depot is required}"
: "${SLURM_CPUS_PER_TASK:?missing Slurm CPU allocation}"

JULIA=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia
CACHE=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v7/nm9/shards/n9_pair_01_02/cache/P1_Z11_X1_Ry1_states.jls

test -x "${JULIA}"
test -f "${DQCP_RBM_DIR}/dqcp_rbm_ec_benchmark.jl"
test -f "${DQCP_RBM_DIR}/benchmark_n9.toml"
test -f "${DQCP_PROJECT}/Project.toml"
test -f "${DQCP_PROJECT}/Manifest.toml"
test -f "${DQCP_KPROJ_SOURCE}"
test -f "${CACHE}"
test ! -e "${DQCP_RBM_OUTDIR}"
test "${SLURM_CPUS_PER_TASK}" -eq 8

mkdir -p "$(dirname "${DQCP_RBM_OUTDIR}")"
control="${DQCP_RBM_OUTDIR}.control.sha256"
time_report="${DQCP_RBM_OUTDIR}.time-v.txt"
test ! -e "${control}"
test ! -e "${time_report}"
sha256sum \
  "${DQCP_RBM_DIR}/dqcp_rbm_ec_benchmark.jl" \
  "${DQCP_RBM_DIR}/RBMCore.jl" \
  "${DQCP_RBM_DIR}/benchmark_n9.toml" \
  "${DQCP_PROJECT}/Project.toml" \
  "${DQCP_PROJECT}/Manifest.toml" \
  "${DQCP_KPROJ_SOURCE}" \
  "${CACHE}" > "${control}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

if [[ -x /usr/bin/time ]]; then
  srun --cpu-bind=cores /usr/bin/time -v -o "${time_report}" \
    "${JULIA}" --startup-file=no --threads="${SLURM_CPUS_PER_TASK}" \
    --project="${DQCP_PROJECT}" \
    "${DQCP_RBM_DIR}/dqcp_rbm_ec_benchmark.jl" \
    --config="${DQCP_RBM_DIR}/benchmark_n9.toml" \
    --initial-cache="${CACHE}" \
    --outdir="${DQCP_RBM_OUTDIR}"
else
  printf '%s\n' \
    'GNU /usr/bin/time is unavailable on this compute node.' \
    'Use summary.toml memory.julia_process_peak_rss_bytes and Slurm sacct MaxRSS.' \
    > "${time_report}"
  srun --cpu-bind=cores \
    "${JULIA}" --startup-file=no --threads="${SLURM_CPUS_PER_TASK}" \
    --project="${DQCP_PROJECT}" \
    "${DQCP_RBM_DIR}/dqcp_rbm_ec_benchmark.jl" \
    --config="${DQCP_RBM_DIR}/benchmark_n9.toml" \
    --initial-cache="${CACHE}" \
    --outdir="${DQCP_RBM_OUTDIR}"
fi

test -s "${DQCP_RBM_OUTDIR}/summary.toml"
test -s "${DQCP_RBM_OUTDIR}/SHA256SUMS"
grep -q '^physics_pass = true$' "${DQCP_RBM_OUTDIR}/summary.toml"
(cd "${DQCP_RBM_OUTDIR}" && sha256sum -c SHA256SUMS)
echo "PASS result=${DQCP_RBM_OUTDIR} time_report=${time_report}"
echo "After completion: sacct -j ${SLURM_JOB_ID} --format=JobID,Elapsed,TotalCPU,MaxRSS,State,ExitCode"

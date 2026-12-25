#!/usr/bin/env bash
# Reviewed control only. This file is intentionally not submitted here.
# The exact-L packed/lazy actions are serial; one physical core prevents a
# misleading comparison with the eight-core FuzzifiED N=9 job.
#SBATCH --job-name=dqcp-exactl-n8-ec
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail
umask 077

: "${DQCP_RBM_DIR:?absolute deployed RBM directory is required}"
: "${DQCP_EXACT_L_PROJECT:?absolute pinned Julia project is required}"
: "${DQCP_EXACT_L_OUTDIR:?new absolute output directory is required}"
: "${JULIA_DEPOT_PATH:?readable Julia depot is required}"
: "${SLURM_CPUS_PER_TASK:?missing Slurm CPU allocation}"

JULIA=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia
BACKEND="${DQCP_RBM_DIR}/../exact_l_backend/FourTowerDQCP.jl"

test -x "${JULIA}"
test "${SLURM_CPUS_PER_TASK}" -eq 1
test -f "${DQCP_RBM_DIR}/exact_l_rbm_ec_regression.jl"
test -f "${DQCP_RBM_DIR}/FourTowerRBMAdapter.jl"
test -f "${DQCP_RBM_DIR}/RBMCore.jl"
test -f "${BACKEND}"
test -f "${DQCP_EXACT_L_PROJECT}/Project.toml"
test ! -e "${DQCP_EXACT_L_OUTDIR}"

mkdir -p "$(dirname "${DQCP_EXACT_L_OUTDIR}")"
control="${DQCP_EXACT_L_OUTDIR}.control.sha256"
time_report="${DQCP_EXACT_L_OUTDIR}.time-v.txt"
test ! -e "${control}"
test ! -e "${time_report}"
sha256sum \
  "${DQCP_RBM_DIR}/exact_l_rbm_ec_regression.jl" \
  "${DQCP_RBM_DIR}/FourTowerRBMAdapter.jl" \
  "${DQCP_RBM_DIR}/RBMCore.jl" \
  "${BACKEND}" \
  "${DQCP_EXACT_L_PROJECT}/Project.toml" > "${control}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export JULIA_NUM_THREADS=1

if [[ -x /usr/bin/time ]]; then
  srun --cpu-bind=cores /usr/bin/time -v -o "${time_report}" \
    "${JULIA}" --startup-file=no --compiled-modules=no --threads=1 \
    --project="${DQCP_EXACT_L_PROJECT}" \
    "${DQCP_RBM_DIR}/exact_l_rbm_ec_regression.jl" \
    --n=8 --krylov-dim=160 --online-repeats=7 --blas-threads=1 \
    --outdir="${DQCP_EXACT_L_OUTDIR}"
else
  printf '%s\n' \
    'GNU /usr/bin/time is unavailable; retain Sys.maxrss and query sacct.' \
    > "${time_report}"
  srun --cpu-bind=cores \
    "${JULIA}" --startup-file=no --compiled-modules=no --threads=1 \
    --project="${DQCP_EXACT_L_PROJECT}" \
    "${DQCP_RBM_DIR}/exact_l_rbm_ec_regression.jl" \
    --n=8 --krylov-dim=160 --online-repeats=7 --blas-threads=1 \
    --outdir="${DQCP_EXACT_L_OUTDIR}"
fi

test -s "${DQCP_EXACT_L_OUTDIR}/summary.toml"
test -s "${DQCP_EXACT_L_OUTDIR}/snapshots.csv"
test -s "${DQCP_EXACT_L_OUTDIR}/queries.csv"
grep -q '^physics_pass = true$' "${DQCP_EXACT_L_OUTDIR}/summary.toml"
echo "PASS result=${DQCP_EXACT_L_OUTDIR} time_report=${time_report}"
echo "After completion: sacct -j ${SLURM_JOB_ID} --format=JobID,Elapsed,TotalCPU,MaxRSS,State,ExitCode"

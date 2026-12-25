#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --job-name=ising_af_gk_20261220_run_v1-ed
#SBATCH --output=/scratch/researcher/ising_af_gk_20261220_run_v1/private/ed/%j.stdout
#SBATCH --error=/scratch/researcher/ising_af_gk_20261220_run_v1/private/ed/%j.stderr
set -euo pipefail
umask 077
test -z "${SLURM_ARRAY_TASK_ID:-}"
export GK_JOB="${SLURM_JOB_ID:?}"
export GK_MANIFEST=18e3adad644b186d7b1e30225240c07940a2e96bfb1bdbbc2a22c1a9ca26c829
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /scratch/researcher/ising_af_gk_20261220_run_v1
sha256sum -c --quiet deployment.sha256
exec 3< /scratch/researcher/ising_af_gk_20261220_run_v1/keys/ed.key
exec /scratch/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s /scratch/researcher/ising_af_gk_20261220_run_v1/sources/ed/supervisor.py /scratch/researcher/ising_af_gk_20261220_run_v1/manifests/ed.json /scratch/researcher/ising_af_gk_20261220_run_v1/receipts/ed/receipt.boxlines

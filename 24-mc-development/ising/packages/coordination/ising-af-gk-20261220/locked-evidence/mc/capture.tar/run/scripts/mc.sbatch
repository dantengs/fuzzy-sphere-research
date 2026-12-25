#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=12:00:00
#SBATCH --job-name=ising_af_gk_20261220_run_v1-mc
#SBATCH --output=/scratch/researcher/ising_af_gk_20261220_run_v1/private/mc/%j.stdout
#SBATCH --error=/scratch/researcher/ising_af_gk_20261220_run_v1/private/mc/%j.stderr
set -euo pipefail
umask 077
test -z "${SLURM_ARRAY_TASK_ID:-}"
export GK_JOB="${SLURM_JOB_ID:?}"
export GK_MANIFEST=73c50d4a3dc940de57349ad62767cee5c63d90b3015897c077a108b1731ddce3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /scratch/researcher/ising_af_gk_20261220_run_v1
sha256sum -c --quiet deployment.sha256
exec 3< /scratch/researcher/ising_af_gk_20261220_run_v1/keys/mc.key
exec /scratch/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s /scratch/researcher/ising_af_gk_20261220_run_v1/sources/mc/supervisor.py /scratch/researcher/ising_af_gk_20261220_run_v1/manifests/mc.json /scratch/researcher/ising_af_gk_20261220_run_v1/receipts/mc/receipt.boxlines

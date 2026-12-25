#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --constraint=epyc9755
#SBATCH --nodelist=example-node-384-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:03:00
#SBATCH --no-requeue
#SBATCH --job-name=ising-n3-dummy-capacity
#SBATCH --output=/nfs/work/researcher/ising_af_gk_v2_20261220_ops/n3-capacity-r2/private/%j.stdout
#SBATCH --error=/nfs/work/researcher/ising_af_gk_v2_20261220_ops/n3-capacity-r2/private/%j.stderr
set -euo pipefail
umask 077
export PATH=/usr/bin:/bin
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
test -z "${SLURM_ARRAY_TASK_ID:-}"
test "${SLURM_RESTART_COUNT:-0}" = 0
test "$(hostname -s)" = example-node-384-1
cd /nfs/work/researcher/ising_af_gk_v2_20261220_ops/n3-capacity-r2
test "$(sha256sum SHA256SUMS | cut -d ' ' -f 1)" = "${CAPACITY_INVENTORY_SHA256:?}"
sha256sum -c --quiet SHA256SUMS
exec /usr/bin/srun --export=ALL --ntasks=1 --cpus-per-task=1 --cpu-bind=threads --hint=nomultithread /nfs/work/researcher/ising_af_gk_v2_20261220_ops/runtime/bin/python -B -E -s /nfs/work/researcher/ising_af_gk_v2_20261220_ops/n3-capacity-r2/run_capacity.py

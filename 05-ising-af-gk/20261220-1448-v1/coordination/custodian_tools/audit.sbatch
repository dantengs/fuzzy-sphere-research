#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --nodelist=epyc7j13-256-0
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
#SBATCH --job-name=ising-gk-custody-v1
#SBATCH --output=/nfs/work/researcher/ising_af_gk_20261220_ops/custodian-v1/%j.stdout
#SBATCH --error=/nfs/work/researcher/ising_af_gk_20261220_ops/custodian-v1/%j.stderr
set -euo pipefail
umask 077
ulimit -c 0
cd /nfs/work/researcher/ising_af_gk_20261220_ops/custodian-v1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
echo '444fb3db904ab6bf52b45771dfb7e8607cd83d36be36235cd788b4c1a184cb4d  launch.py' | sha256sum -c --quiet -
exec /nfs/work/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s ./launch.py "${1:?registered authorization digest required}"

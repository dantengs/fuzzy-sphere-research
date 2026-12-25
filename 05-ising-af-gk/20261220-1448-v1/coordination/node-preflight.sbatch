#!/bin/bash
#SBATCH --job-name=ising-af-gk-preflight
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/nfs/work/researcher/ising_af_gk_20261220_ops/preflight-v1-slurm/job-%j.out
#SBATCH --error=/nfs/work/researcher/ising_af_gk_20261220_ops/preflight-v1-slurm/job-%j.err
set -eu
umask 077
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /nfs/work/researcher/ising_af_gk_20261220_ops/runtime/bin/python -B -E -s /nfs/work/researcher/ising_af_gk_20261220_ops/frozen-v1/tools/node_preflight.py --bundle /nfs/work/researcher/ising_af_gk_20261220_ops/frozen-v1 --bundle-sha256 585e52384951e543b9ea13df5fea1285d8bdface06662e61072fe38b8b5cb53e --output /nfs/work/researcher/ising_af_gk_20261220_ops/preflight-v1

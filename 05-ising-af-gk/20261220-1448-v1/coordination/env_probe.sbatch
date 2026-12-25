#!/bin/bash
#SBATCH --job-name=ising_af_gk_env
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=512M
#SBATCH --time=00:03:00
#SBATCH --output=/nfs/work/researcher/ising_af_gk_20261220_ops/env-%j.out
#SBATCH --error=/nfs/work/researcher/ising_af_gk_20261220_ops/env-%j.err
set -eu
umask 077
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
exec /usr/bin/python3 -I -B -S /nfs/work/researcher/ising_af_gk_20261220_ops/env_probe.py

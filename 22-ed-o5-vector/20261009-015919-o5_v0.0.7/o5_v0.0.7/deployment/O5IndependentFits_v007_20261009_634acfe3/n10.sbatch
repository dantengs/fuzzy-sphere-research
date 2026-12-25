#!/bin/bash
#SBATCH --job-name=O5fit007_N10_634acfe3
#SBATCH --partition=long
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --mem=350G
#SBATCH --time=14-00:00:00
#SBATCH --output=/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/slurm-%j.err
set -euo pipefail
cd '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3'
sha256sum --check --quiet source.sha256
export JULIA_DEPOT_PATH='/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/depot:/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot'
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=64 OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
srun --cpu-bind=cores '/cluster/releases/current/software/python/3.13.15/bin/python3' code/o5_v0.0.7/fit_driver.py --n 10 --threads 64 --julia '/cluster/releases/current/software/julia/1.11.7/bin/julia' --project '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/code/o5_v0.0.2/runtime' --output '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/results/n10' --memory-gib 320 --seconds-per-block 172800 --resume
sha256sum --check --quiet source.sha256

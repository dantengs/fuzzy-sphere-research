#!/bin/bash
#SBATCH --job-name=O5fit007_pre_634acfe3
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/slurm-%j.err
set -euo pipefail
cd '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3'
sha256sum --check --quiet source.sha256
export JULIA_DEPOT_PATH='/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/depot:/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot'
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
'/cluster/releases/current/software/python/3.13.15/bin/python3' -m unittest discover -s code/o5_v0.0.7 -p 'test_*.py' -v
srun --cpu-bind=cores '/cluster/releases/current/software/python/3.13.15/bin/python3' code/o5_v0.0.7/fit_driver.py --n 6 --threads 4 --julia '/cluster/releases/current/software/julia/1.11.7/bin/julia' --project '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/code/o5_v0.0.2/runtime' --output '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/preflight_n6' --memory-gib 12 --seconds-per-block 1800 --resume --smoke
srun --cpu-bind=cores '/cluster/releases/current/software/python/3.13.15/bin/python3' code/o5_v0.0.7/fit_driver.py --n 6 --threads 4 --julia '/cluster/releases/current/software/julia/1.11.7/bin/julia' --project '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/code/o5_v0.0.2/runtime' --output '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3/preflight_n6' --memory-gib 12 --seconds-per-block 1800 --resume --smoke
'/cluster/releases/current/software/python/3.13.15/bin/python3' code/o5_v0.0.7/verify_smoke.py preflight_n6

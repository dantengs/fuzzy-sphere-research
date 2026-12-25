#!/bin/bash
#SBATCH --job-name=O5v006_N4r1_e55af00e
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc7j13
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/slurm-%j.err
set -euo pipefail
cd '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e'
sha256sum --check --quiet source.sha256
export JULIA_DEPOT_PATH='/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot'
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=4 OMP_NUM_THREADS=4
export PYTHONUNBUFFERED=1
srun --cpu-bind=cores '/cluster/releases/current/software/python/3.13.15/bin/python3' -m unittest discover -s code/o5_v0.0.6 -p 'test_serial_controller.py' -v
srun --cpu-bind=cores '/cluster/releases/current/software/python/3.13.15/bin/python3' code/o5_v0.0.6/serial_controller.py --julia '/cluster/releases/current/software/julia/1.11.7/bin/julia' --project '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/code/o5_v0.0.2/runtime' --code-root '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/code/o5_v0.0.6' --output '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/results_n4_retry1' --plan '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/code/o5_v0.0.6/plan_n4.json' --threads 4 --memory-gib 12 --seconds-per-phase 1800 
'/cluster/releases/current/software/python/3.13.15/bin/python3' code/o5_v0.0.6/verify_preflight.py '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/results_n4_retry1'
sha256sum --check --quiet source.sha256

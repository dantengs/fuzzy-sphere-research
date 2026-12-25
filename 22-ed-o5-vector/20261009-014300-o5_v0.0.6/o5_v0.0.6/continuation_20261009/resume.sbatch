#!/bin/bash
#SBATCH --job-name=O5v006_N10_L3_resume
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --mem=300G
#SBATCH --time=7-00:00:00
#SBATCH --output=/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/slurm-%j.err
set -euo pipefail
cd '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e'
sha256sum --check --quiet source.sha256
export JULIA_DEPOT_PATH='/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot'
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=64 OMP_NUM_THREADS=64
export PYTHONUNBUFFERED=1
srun --cpu-bind=cores '/cluster/releases/current/software/python/3.13.15/bin/python3' code/o5_v0.0.6/serial_controller.py --julia '/cluster/releases/current/software/julia/1.11.7/bin/julia' --project '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/code/o5_v0.0.2/runtime' --code-root '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/code/o5_v0.0.6' --output '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/results_n10' --plan '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/code/o5_v0.0.6/plan_n10.json' --threads 64 --memory-gib 270 --seconds-per-phase 86400 --require-epyc9755 --resume
sha256sum --check --quiet source.sha256

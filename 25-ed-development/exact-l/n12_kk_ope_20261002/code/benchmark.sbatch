#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1450G
#SBATCH --time=03:00:00
#SBATCH --job-name=N12ThreadSweep
#SBATCH --output=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/results/bench-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/results/bench-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$ROOT/code"
sha256sum -c deployment.sha256
exec 8>"$ROOT/benchmark.lock"
flock -n 8 || exit 73
python3 monitor_resources.py 1350 "$ROOT/telemetry/${SLURM_JOB_ID}-thread_benchmark" -- \
 python3 launch_xeon96_physical.py /cluster/releases/current/software/julia/1.11.7/bin/julia \
 --startup-file=no --project="$PKG" --threads=96 select_blas_threads.jl \
 "$ROOT/inputs/source" "$ROOT/results/thread_benchmark"
echo THREAD_BENCHMARK_COMPLETE

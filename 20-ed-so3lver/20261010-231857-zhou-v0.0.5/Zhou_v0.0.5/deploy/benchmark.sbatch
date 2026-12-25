#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1450G
#SBATCH --time=08:00:00
#SBATCH --job-name=Zhou005_CPU_Benchmark
#SBATCH --output=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/bench-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/bench-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006
cd "$ROOT"
sha256sum -c deployment.sha256
exec 9>"$ROOT/benchmark.lock"
flock -n 9 || exit 73
exec bash "$ROOT/deploy/run_benchmark.sh"

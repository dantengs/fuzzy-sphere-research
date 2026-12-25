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
#SBATCH --time=3-00:00:00
#SBATCH --job-name=N12FixedG_KK_OPE_CPU
#SBATCH --output=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/results/slurm-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu
cd "$ROOT/code"
sha256sum -c deployment.sha256
exec 9>"$ROOT/run.lock"
flock -n 9 || { echo 'Another writer owns this output';exit 73; }
mkdir -p "$ROOT/depot" "$ROOT/telemetry"
exec bash "$ROOT/code/run_pipeline.sh"

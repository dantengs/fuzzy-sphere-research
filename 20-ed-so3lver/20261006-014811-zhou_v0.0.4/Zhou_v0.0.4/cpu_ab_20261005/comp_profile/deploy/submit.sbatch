#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=350G
#SBATCH --time=12:00:00
#SBATCH --job-name=Zhou004_Alloc_N8N10_AB
#SBATCH --output=/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/results/slurm-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005
cd "$ROOT"
sha256sum -c deployment.sha256
exec 9>"$ROOT/run.lock"
flock -n 9 || exit 73
exec bash "$ROOT/deploy/run_ab.sh"

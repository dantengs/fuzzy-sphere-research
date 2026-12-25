#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-256-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=120G
#SBATCH --time=04:00:00
#SBATCH --job-name=LockedSO5Compare
#SBATCH --output=/nfs/work/researcher/LockedSO5Test_20261002/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/LockedSO5Test_20261002/results/slurm-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/LockedSO5Test_20261002
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$ROOT/code"
sha256sum -c deployment.sha256
test "$(sha256sum "$ROOT/KrylovKit.jl/src/eigsolve/lockedlanczos.jl" | cut -d' ' -f1)" = 7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad
exec 9>"$ROOT/run.lock"
flock -n 9 || exit 73
for n in 6 10; do
    python3 monitor_resources.py 110 "$ROOT/results/job${SLURM_JOB_ID}-N${n}-resources" -- \
      python3 launch_physical.py 32 "$JULIA" --startup-file=no --project="$ROOT/env" --threads=32 \
      "$ROOT/code/test_so5.jl" "$n" "$ROOT/results/N$n" "$ROOT/inputs/N10"
done
echo "SO5_LOCKED_COMPARISON_COMPLETE UTC=$(date -u +%FT%TZ)"

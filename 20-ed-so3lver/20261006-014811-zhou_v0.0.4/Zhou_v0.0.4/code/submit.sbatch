#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=350G
#SBATCH --time=1-00:00:00
#SBATCH --job-name=Zhou004_N10LockedTune
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/results/slurm-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export TUNING_ANCHOR_TOML=$ROOT/code/n10_anchors.toml
cd "$ROOT/code"
sha256sum -c deployment.sha256
exec 9>"$ROOT/run.lock"
flock -n 9 || exit 73
"$PYTHON" release_gate.py "$ROOT"
lscpu > "$ROOT/receipts/lscpu-${SLURM_JOB_ID}.txt"
export SO5_SEG_CACHE_MIB=16 ZHOU_CHECK_H_RESIDUAL=1 ZHOU_BLOCKS=s0_s0_L0,s0_s0_L2,s0_s1_L1
export TUNING_EXCLUSIVE_PHYSICAL_CORES=256
"$JULIA" --startup-file=no --project="$ROOT/env" --threads=4 "$ROOT/code/run_so5_resume.jl" 6 0.9437 8 "$ROOT/smoke/source_n6" 2 1e-9
"$JULIA" --startup-file=no --project="$ROOT/env" --threads=4 "$ROOT/code/locked_g_scan.jl" 6 "$ROOT/smoke/source_n6" "$ROOT/smoke/locked_n6" "$ROOT/code" 4 smoke
unset ZHOU_BLOCKS
export SO5_SEG_CACHE_MIB=256
echo "BEGIN_N10_LOCKED_TUNING UTC=$(date -u +%FT%TZ) job=$SLURM_JOB_ID branch=zhou_v0.0.4 exclusive_physical_cores=256"
python3 "$ROOT/code/monitor_resources.py" 330 "$ROOT/telemetry/job${SLURM_JOB_ID}-scan" -- \
 python3 "$ROOT/code/launch_256_physical.py" "$JULIA" --startup-file=no --project="$ROOT/env" --threads=256 \
 "$ROOT/code/locked_g_scan.jl" 10 "$ROOT/inputs/source" "$ROOT/results/scan" "$ROOT/code" 256 scan
echo "END_N10_LOCKED_TUNING UTC=$(date -u +%FT%TZ)"

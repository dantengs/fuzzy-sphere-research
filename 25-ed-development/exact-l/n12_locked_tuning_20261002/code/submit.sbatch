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
#SBATCH --time=5-00:00:00
#SBATCH --job-name=N12LockedGTune
#SBATCH --output=/nfs/work/researcher/ZhouN12LockedTuning_20261002/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouN12LockedTuning_20261002/results/slurm-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12LockedTuning_20261002
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
cd "$ROOT/code"
sha256sum -c deployment.sha256
exec 9>"$ROOT/run.lock"
flock -n 9 || exit 73
"$PYTHON" "$ROOT/code/release_gate.py" "$ROOT"
export OPENBLAS_NUM_THREADS=2 TUNING_BUILD_BLAS=2 SO5_SEG_CACHE_MIB=16 ZHOU_CHECK_H_RESIDUAL=1
export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L2,s0_s1_L1
"$JULIA" --startup-file=no --project="$ROOT/env" --threads=4 "$ROOT/code/run_so5_resume.jl" 6 0.9437 8 "$ROOT/smoke/source_n6" 2 1e-9
"$JULIA" --startup-file=no --project="$ROOT/env" --threads=4 "$ROOT/code/locked_g_scan.jl" 6 "$ROOT/smoke/source_n6" "$ROOT/smoke/locked_n6" "$ROOT/code" 4 smoke
unset ZHOU_BLOCKS
export OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64 TUNING_BUILD_BLAS=64 SO5_SEG_CACHE_MIB=256
echo "BEGIN_N12_TUNING job=$SLURM_JOB_ID builder_BLAS=64 action_BLAS=1 physical_cores=96 UTC=$(date -u +%FT%TZ)"
python3 "$ROOT/code/monitor_resources.py" 1350 "$ROOT/telemetry/job${SLURM_JOB_ID}-scan" -- \
 python3 "$ROOT/code/launch_xeon96_physical.py" "$JULIA" --startup-file=no --project="$ROOT/env" --threads=96 \
 "$ROOT/code/locked_g_scan.jl" 12 "$ROOT/inputs/source" "$ROOT/results/scan" "$ROOT/code" 96 scan
echo "END_N12_TUNING UTC=$(date -u +%FT%TZ)"

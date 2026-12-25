#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --time=02:00:00
set -euo pipefail
DEPLOY=$1
OUT=$2
MODE=$3
CORES=$4
WORKERS=$5
N=${6:-9}
mkdir -p "$OUT"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
{ date -u; hostname; lscpu; scontrol show job "$SLURM_JOB_ID"; squeue -w "$SLURMD_NODENAME"; } > "$OUT/node.txt"
TIME_WRAPPER=()
if [ -x /usr/bin/time ]; then TIME_WRAPPER=(/usr/bin/time -v -o "$OUT/time-v.txt"); fi
srun --cpu-bind=cores --cpus-per-task="$CORES" "${TIME_WRAPPER[@]}" python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus "$CORES" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 --project="$DEPLOY/cluster" "$DEPLOY/cluster/n9_campaign.jl" --N "$N" --mode "$MODE" --workers "$WORKERS" --repetitions 3 --allocated-cores "$CORES" --output "$OUT"

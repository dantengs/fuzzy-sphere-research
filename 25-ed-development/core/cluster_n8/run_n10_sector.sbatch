#!/bin/bash
# N=10 staged pipeline: one sector per job. Submit with per-sector node/time, e.g.
#   sbatch -t 12:00:00 --nodelist=example-node-384-1 -J o5-n10-scalar \
#     run_n10_sector.sbatch $DEPLOY $OUT o5 10 scalar
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=0
set -euo pipefail
DEPLOY=$1
OUT=$2
MODEL=$3
N=${4:-10}
SECTOR=$5
CORES=${SLURM_CPUS_PER_TASK:-64}
mkdir -p "$OUT/telemetry/$SECTOR"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export MALLOC_CONF="dirty_decay_ms:5000,muzzy_decay_ms:5000"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/telemetry/$SECTOR/node.txt"
srun --cpu-bind=cores --cpus-per-task="$CORES" python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/telemetry/$SECTOR" --cpus "$CORES" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" ${HEAP_HINT:+--heap-size-hint=$HEAP_HINT} --gcthreads=${GCTHREADS:-1} --project="$DEPLOY" "$DEPLOY/experiments/n10_stages.jl" sector "$MODEL" "$N" "$SECTOR" "$OUT"


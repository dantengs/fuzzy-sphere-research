#!/bin/bash
# N=10 staged pipeline: cross-sector analysis, depends on all four sector jobs.
#   sbatch -t 24:00:00 --nodelist=example-node-512-0 -J o5-n10-analysis \
#     --dependency=afterok:$J1:$J2:$J3:$J4 \
#     run_n10_analysis.sbatch $DEPLOY $OUT o5 10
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
CORES=${SLURM_CPUS_PER_TASK:-64}
mkdir -p "$OUT/telemetry/analysis"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export MALLOC_CONF="dirty_decay_ms:5000,muzzy_decay_ms:5000"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/telemetry/analysis/node.txt"
srun --cpu-bind=cores --cpus-per-task="$CORES" python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/telemetry/analysis" --cpus "$CORES" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" ${HEAP_HINT:+--heap-size-hint=$HEAP_HINT} --gcthreads=1 --project=$DEPLOY "$DEPLOY/experiments/n10_stages.jl" analysis "$MODEL" "$N" "$OUT"


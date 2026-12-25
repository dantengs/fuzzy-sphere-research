#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --time=7-00:00:00
set -uo pipefail
BASE=$1
OPT=$2
N=$3
COUPLING=$4
OUT=$5
CORES=$SLURM_CPUS_PER_TASK
mkdir -p "$OUT"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_PKG_PRECOMPILE_AUTO=0
scontrol show job "$SLURM_JOB_ID" > "$OUT/job.txt"
ALL_STATUS=0
for VERSION in baseline optimized; do
    DEPLOY=$BASE
    [ "$VERSION" = optimized ] && DEPLOY=$OPT
    export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
    DEST="$OUT/$VERSION"
    mkdir -p "$DEST"
    echo "START N=$N version=$VERSION V0=$COUPLING cores=$CORES"
    srun --cpu-bind=cores python3 "$OPT/cluster/measure.py" --bind-physical --output "$DEST/telemetry" --cpus "$CORES" -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$CORES" --gcthreads=1 "$DEPLOY/experiments/n8_pipeline.jl" dqcp "$N" "$DEST/physics" "$COUPLING"
    STATUS=$?
    echo "$STATUS" > "$DEST/pipeline_exitcode.txt"
    [ "$STATUS" -eq 0 ] || ALL_STATUS=1
    if [ "$STATUS" -eq 0 ]; then
        srun --cpu-bind=cores python3 "$OPT/cluster/measure.py" --bind-physical --output "$DEST/full_validation_telemetry" --cpus "$CORES" -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$CORES" --gcthreads=1 "$OPT/experiments/memory_final_full_residuals.jl" "$DEPLOY" "$N" "$COUPLING" "$DEST/physics" "$DEST/full_residuals.toml"
        STATUS=$?
        echo "$STATUS" > "$DEST/full_validation_exitcode.txt"
        [ "$STATUS" -eq 0 ] || ALL_STATUS=1
    fi
done
exit "$ALL_STATUS"
